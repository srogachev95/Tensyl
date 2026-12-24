"""Refine entire instability searches to avoid following a single local mode."""

from __future__ import annotations

from dataclasses import replace
from math import gcd

import numpy as np

from tensyl.shells.accuracy import Convergence, evidence, limits, passed, symmetry


def _cutoffs(control, required=0, *, coupled=False):
    stop = min(control.max_order, control.max_pairs) if coupled else control.max_order
    if stop < required:
        raise ValueError("Increase the order limit to include all retained and applied harmonics.")
    # Always screen the whole configured window. Apparent stationarity
    # over a low band can miss a distant lower family.
    return sorted({max(required, 1, stop - control.guard), stop})


def _row(orders, value, prior, status, edge):
    same = prior and prior["outcome"] == status
    drift = None
    if same and (value is None) == (prior["estimate"] is None):
        drift = (
            0.0
            if value is None
            else abs(value - prior["estimate"])
            / max(abs(value), abs(prior["estimate"]), np.finfo(float).tiny)
        )
    return dict(orders=list(orders), outcome=status, estimate=value, drift=drift, edge=bool(edge))


def _report(history, control):
    row = history[-1]
    resolved = (
        row["drift"] is not None
        and row["drift"] <= control.stability
        and not row["edge"]
        and not row["outcome"].startswith("unresolved")
        and row["outcome"] not in ("invalid_inventory", "solver_limit", "unstable_preload")
        and all(passed(check, control) for check in row.get("equilibria", []))
    )
    return Convergence(
        "resolved_on_mesh" if resolved else "order_limit",
        tuple(row["orders"]),
        tuple(history),
        control,
    )


def mode_check(state, control, solve):
    """Check both phases of every trial order, independent of load symmetry."""
    report = getattr(state, "convergence", None)
    control = limits(control or (report.limits if report else None))
    retained = getattr(state.model, "orders", (0,))
    history = []
    for n in _cutoffs(control):
        orders = tuple(sorted(set(range(n + 1)) | set(retained)))
        result = solve(orders)
        value = result.reciprocal if hasattr(result, "reciprocal") else result.ratio
        edge = (
            sum(v for k, v in zip(result.orders, result.energy_fractions, strict=True) if k >= n)
            > control.work
        )
        row = _row(orders, value, history[-1] if history else None, "spectrum", edge)
        row["equilibrium_orders"] = list(retained)
        history.append(row)
    checks = (
        [report.history[-1]]
        if report and report.limits.guard >= control.guard
        else _state_check(state, control)
    )
    history[-1]["equilibria"] = checks
    proof = _report(history, control)
    if (
        result.equilibrium_residual > control.force
        or (report and not report.resolved)
        or not all(passed(check, control) for check in checks)
    ):
        proof = replace(proof, status="unresolved_equilibrium")
    return replace(result, convergence=proof)


def _state_check(state, control):
    if state is None or not hasattr(state.model, "orders") or state.model.orders == (0,):
        return []
    base = getattr(state.model, "base", state.model)
    stride, counts, _ = symmetry(base, state.loads)
    repeat = gcd(*state.model.orders, stride)
    upper = state.model.orders[-1] + control.guard * repeat
    expanded = tuple(sorted(set(range(0, upper + 1, repeat)) | counts))
    return [evidence(state, expanded)]


def capability(model, test, control, options):
    """Recheck the preload, all intervening samples and the bracket on each space."""
    from tensyl.shells._stage_path import search

    control = limits(control)
    loads = tuple(options["preload_loads"])
    options["preload_loads"] = loads
    actions = (*loads, test)
    coupled = (
        model.width > 1
        or model.patterned
        or any(getattr(a, "order", 0) or getattr(a, "pattern", None) for a in actions)
    )
    required = max(model.orders[-1], *(getattr(a, "order", 0) for a in actions))
    history = []
    for n in _cutoffs(control, required, coupled=coupled):
        orders = tuple(range(n + 1))
        result = search(model, test, orders=orders, **options)
        edge = bool({"order_at_search_boundary", "coupled_basis_edge"} & set(result.findings))
        estimate = result.prediction if result.method == "linear" else result.critical
        row = _row(orders, estimate, history[-1] if history else None, result.status, edge)
        history.append(row)
        point = result.event or result.last_stable
        if point is not None:
            state = point.state
            row["equilibrium_orders"] = list(state.model.orders)
            if coupled:
                row["equilibria"] = _state_check(state, control)
                if result.method == "linear" and state.model.restraint is None:
                    from tensyl.shells.capability import Path

                    path = Path(state.model, test, options["preload"], loads)
                    case, applied = path.at(1.0)
                    trial = state.model.solve(case, loads=applied, geometry="linear")
                    row["equilibria"].extend(_state_check(trial, control))
        if result.status in ("unresolved", "invalid_inventory"):
            break
    result.convergence = _report(history, control)
    if not result.convergence.resolved and result.status not in (
        "invalid_inventory",
        "unresolved",
        "unstable_preload",
    ):
        result.findings.append("harmonic_" + result.convergence.status)
        result.diagnostic = "Inspect the last estimate and enlarge the angular search."
        result.status = "unresolved"
    return result


def _basis(base, loads, control, maximum):
    stride, _, required = symmetry(base, loads)
    if not stride and not loads:
        return base
    stride = stride or 1
    stop = min(control.max_pairs * stride, maximum)
    if max(required, default=0) > stop:
        raise ValueError("Include the applied harmonic orders in the equilibrium window.")
    if stop < stride:
        raise ValueError("Increase the order limit to cover the first repeating harmonic.")
    return base.fourier(orders=range(0, stop + 1, stride))


def path_check(base, increment, control, options, orders):
    from tensyl.shells.stability import search

    control = limits(control)
    loads = (*options["loads"], *options["preload_loads"])
    stride, _, required = symmetry(base, loads)
    history = []
    if orders is not None:
        requested = tuple(sorted(orders))
        if not requested:
            raise ValueError("Choose at least one trial order.")
        windows = [requested]
    else:
        minimum = max(stride, *required) if required else stride
        windows = [tuple(range(n + 1)) for n in _cutoffs(control, minimum)]
    for trial in windows:
        model = _basis(base, loads, control, max(trial))
        if model is base:
            args = {k: v for k, v in options.items() if k not in ("loads", "preload_loads")}
            result = search(base, increment, orders=trial, **args)
            edge = any(m.order == max(trial) for m in result.modes)
        else:
            result = model.buckling(
                increment,
                orders=trial,
                cyclic=model.repeats > 1,
                equilibrium_tolerance=control.force,
                **options,
            )
            check = result.upper_check or result.lower_check
            edge = check.dominant_order == max(trial)
        if orders is not None:
            return result
        row = _row(trial, result.factor, history[-1] if history else None, result.status, edge)
        row["equilibria"] = _state_check(result.upper_state or result.lower_state, control)
        row["equilibrium_orders"] = list(getattr(model, "orders", (0,)))
        history.append(row)
    return replace(result, convergence=_report(history, control))


def trace_check(base, increment, control, options):
    from tensyl.shells.continuation import trace

    control = limits(control)
    loads = (*options["loads"], *options["preload_loads"])
    stride, _, required = symmetry(base, loads)
    if not stride and not loads:
        return trace(base, increment, **options)
    stride = stride or 1
    cap = min(control.max_order // stride, control.max_pairs)
    history = []
    for count in sorted({max(1, cap // 2, max(required, default=0) // stride), cap}):
        model = _basis(base, loads, control, count * stride)
        path = model.trace(increment, **options)
        row = _row(
            model.orders,
            path.turns[0].factor if path.turns else path.points[-1].factor,
            history[-1] if history else None,
            path.status,
            path.status == "step_too_small",
        )
        row["equilibria"] = [
            check for p in path.points for check in _state_check(p.solution(), control)
        ]
        history.append(row)
    return replace(path, convergence=_report(history, control))


def fixed_path(model, increment, accuracy, options):
    """Enlarge all perturbation families on a prescribed equilibrium basis."""
    from tensyl.shells._coupled_path import scan

    control = limits(accuracy)
    history = []
    for n in _cutoffs(control):
        trial = tuple(sorted(set(range(n + 1)) | set(model.orders)))
        result = scan(model, increment, orders=trial, **options)
        check = result.upper_check or result.lower_check
        row = _row(
            trial,
            result.factor,
            history[-1] if history else None,
            result.status,
            check.dominant_order >= n,
        )
        row["equilibria"] = _state_check(result.upper_state or result.lower_state, control)
        row["equilibrium_orders"] = list(model.orders)
        history.append(row)
    return replace(result, convergence=_report(history, control))
