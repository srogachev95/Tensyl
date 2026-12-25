"""Refine entire instability searches to avoid following a single local mode."""

from __future__ import annotations

from dataclasses import replace
from math import gcd

import numpy as np

from tensyl.shells.analysis.accuracy import Convergence, evidence, limits, passed, symmetry
from tensyl.shells.analysis.capability import progress
from tensyl.shells.results.evidence import Evidence, Status
from tensyl.shells.results.sizing import balanced, label, pair_reason


def refine(windows, solve, compare, *, stop=None):
    """Solve each prescribed window and compare it with its immediate predecessor.

    Keep only the latest full result and compact evidence for every level.
    Some path tests must stop on an invalid inventory or unresolved solve.
    """
    history: list[Evidence] = []
    current = None
    for index, window in enumerate(windows):
        current = solve(window, current, index)
        row = compare(window, current, history[-1] if history else None)
        history.append(row)
        if stop is not None and stop(row):
            break
    if current is None:
        raise ValueError("Choose at least one refinement window.")
    return current, history


def _audit(rows, control):
    """Retain the angular checks, releasing each assembled tangent after use."""

    def check(factor, state):
        balance = None
        for record in _state_check(state, control):
            rows.append(dict(factor=float(factor), **record))
            if record["basis"]["knots"]:
                balance = record["balance"]
        return balance

    return check


def _record_path(row, result, checks):
    row["equilibria"] = checks
    row["rejected"] = [dict(factor=f, diagnostic=msg) for f, msg in result.rejected]
    row["bracket"] = None if result.upper is None else (result.lower, result.upper)
    row["bound"] = result.bound
    row["sample_count"] = len(result.samples)
    if hasattr(result, "upper_check"):
        mode = result.upper_check or result.lower_check
        row["mode_residual"] = mode.residual
        row["families"] = [
            dict(factor=s.factor, ratios=[dict(family=k, ratio=r) for k, r in s.family_ratios])
            for s in result.samples
        ]
        row["mode_order"] = mode.dominant_order
    else:
        row["governing_orders"] = [m.order for m in result.modes]
        row["mode_unique"] = len(result.modes) == 1


def _cutoffs(control, required=0, *, coupled=False):
    stop = min(control.max_order, control.max_pairs) if coupled else control.max_order
    if stop < required:
        raise ValueError("Increase the order limit to include all retained and applied harmonics.")
    # Always screen the whole configured window. Apparent stationarity
    # over a low band can miss a distant lower family.
    return sorted({max(required, 1, stop - max(control.guard, stop // 3)), stop})


def _row(orders, value, prior, status, edge):
    growth = bool(prior and set(prior["orders"]) < set(orders))
    drift = None
    if (
        growth
        and prior["outcome"] == status
        and value is not None
        and prior["estimate"] is not None
    ):
        drift = abs(value - prior["estimate"]) / max(
            abs(value), abs(prior["estimate"]), np.finfo(float).tiny
        )
    return Evidence(
        orders=list(orders), outcome=status, estimate=value, drift=drift, edge=bool(edge)
    )


def _bound_reason(row, prior, coupled):
    # A coupled stage records losses, not a measure of proximity to a loss.
    # The signed endpoint remains a useful observation on the tested windows.
    if coupled and "families" not in row:
        return "tested_limit"
    if coupled:
        # The normalized tangent ratios already come from the chain search.
        # A positive sign alone is weak evidence near a change of stability.
        minima = [
            min(
                (r["ratio"] for point in h.get("families", []) for r in point["ratios"]),
                default=np.nan,
            )
            for h in (prior, row)
        ]
        if any(not np.isfinite(v) or v <= 0 for v in minima):
            return "tested_limit"
        if min(minima) <= abs(minima[1] - minima[0]):
            return "tested_limit"
    if row.get("rejected") or prior.get("rejected"):
        return "incomplete_path"


def _search_reason(row, prior, control, screened):
    """Do not let a wider mode search certify the unchanged prestress field."""
    if not screened or prior is None:
        return "search_limit"
    # An edge mode on the first window can move into the interior on
    # the second. Require a matching governing order for that exception.
    if prior["edge"] and not (
        row.get("bracket")
        and (prior.get("mode_order") is not None or prior.get("governing_orders"))
    ):
        return "search_limit"
    eq = row.get("equilibrium_orders", [0])
    coupled = eq != [0]
    if coupled and not set(prior.get("equilibrium_orders", ())) < set(eq):
        return "fixed_prestress"
    if row.get("bound") is not None:
        why = _bound_reason(row, prior, coupled)
        if why:
            return why
    if (
        coupled
        and row.get("repeat", 1) > 1
        and max(prior["equilibrium_orders"]) < 2 * row["repeat"]
    ):
        return "search_limit"
    if row.get("bracket") and not all(h.get("mode_unique", True) for h in (prior, row)):
        return "search_limit"
    for key in ("mode_order", "governing_orders"):
        if row.get("bracket") is not None and row.get(key) != prior.get(key):
            return "search_limit"
    before = prior.get("equilibria", [])
    after = row.get("equilibria", [])
    if coupled and (not before or not after):
        return "unchecked"
    if after and before:
        # Compare the largest predicted correction on each complete path.
        # The two searches can have different numbers of accepted steps.
        for key in ("motion", "force"):
            high = max(after, key=lambda c: c[key])
            low = max(before, key=lambda c: c[key])
            if high[key] > getattr(control, key):
                reason = pair_reason(high, low, control)
                if reason != "settled":
                    return reason
    return "settled"


def _report(history, control):
    row = history[-1]
    prior = history[-2] if len(history) > 1 else None
    # Repeating a target is evidence of reaching it, never of zero load drift.
    repeated_target = bool(
        prior
        and row["outcome"] in ("tested_bound", "no_loss_sampled")
        and prior["outcome"] == row["outcome"]
        and set(prior["orders"]) < set(row["orders"])
        and prior.get("bound") == row.get("bound")
    )
    screened = (
        (repeated_target or row["drift"] is not None and row["drift"] <= control.stability)
        and not row["edge"]
        and row.get("mode_residual", 0.0) <= np.sqrt(control.work)
        and row.get("growth", True)
        and not row["outcome"].startswith("unresolved")
        and row["outcome"]
        not in (
            "invalid_inventory",
            "solver_limit",
            "unstable_preload",
            "incomplete_path",
            "step_too_small",
        )
        and all(balanced(check, control) for check in row.get("equilibria", []))
    )
    resolved = screened and all(passed(c, control) for c in row.get("equilibria", []))
    reason = _search_reason(row, prior, control, screened)
    previous = {}
    for sample in history:
        values = {}
        if sample.get("bound") is not None:
            values["bound"] = sample["bound"]
        if sample["estimate"] is not None:
            name = sample.get("quantity") or {
                "linear_estimate": "prediction",
                "bracketed": "factor",
            }.get(sample["outcome"], "critical" if "bracket" in sample else "path_factor")
            values[name] = sample["estimate"]
        sample["outputs"] = []
        for key, value in values.items():
            old = previous.get(key)
            why = reason if sample is row and old is not None else "unchecked"
            sample["outputs"].append(
                dict(
                    name=key,
                    estimate=value,
                    previous=old,
                    change=None if old is None or key == "bound" else abs(value - old),
                    relative_change=sample["drift"] if key != "bound" else None,
                    status="unchecked"
                    if old is None
                    else "resolved"
                    if why == "settled"
                    else "unresolved",
                    tolerance=None
                    if key == "bound"
                    else control.stability * max(abs(value), abs(old or 0.0)),
                    **label(value, why),
                )
            )
        value = next(iter(values.values()), None)
        sample.update(**label(value, reason if sample is row else "unchecked"))
        previous = values
    return Convergence(
        Status.RESOLVED_ON_MESH if resolved else Status.ORDER_LIMIT,
        tuple(row["orders"]),
        tuple(history),
        control,
    )


def _mode_guard(row, state, mode, control):
    """Apply the wider tangent to the physical witness in reference work coordinates.

    With Tᵀ K0 T = I, applying Tᵀ K0 recovers the coordinates of the
    transferred displacement. A static ratio near zero uses the unloaded
    operator scale. A frozen multiplier uses its own pencil scale.
    """
    if not mode._space or not mode._space.knots:
        return
    from tensyl.shells.analysis._matrix_free import CoupledTangent
    from tensyl.shells.analysis.prestress import _Pencil
    from tensyl.shells.element import _harmonics

    n = max(row["orders"])
    width = max(control.guard, n // 3, state.model.repeats)
    trial = tuple(range(n + width + 1))
    frozen = hasattr(mode, "reciprocal")
    op = _Pencil(state, trial, None) if frozen else CoupledTangent(state, trial)
    q = op.space.transfer(mode._space, mode._amplitude)
    local = q[op._indices].reshape(op.local.shape)
    args = op.space.args(state.model.base._args(state.case, 0.0))
    ref = _harmonics.product(np.zeros_like(local), local, *args, phi=op.phi)
    v = op.metric.adjoint(op._scatter(ref))
    if isinstance(op, _Pencil):
        rhs = mode.reciprocal * op.elastic(v)
        scale = np.linalg.norm(rhs)
    else:
        rhs = mode.ratio * v
        scale = np.linalg.norm(v)
    row.update(
        mode_orders=list(mode.orders),
        mode_tests=list(trial),
        mode_residual=float(np.linalg.norm(op @ v - rhs) / max(scale, np.finfo(float).tiny)),
        edge_fraction=mode.edge_fraction,
    )


def mode_check(state, control, solve):
    """Check both phases of every trial order, independent of load symmetry."""
    report = getattr(state, "convergence", None)
    control = limits(control or (report.limits if report else None))
    retained = getattr(state.model, "orders", (0,))

    def evaluate(n, previous, index):
        orders = tuple(sorted(set(range(n + 1)) | set(retained)))
        return orders, solve(orders)

    def compare(n, current, prior):
        orders, result = current
        value = result.reciprocal if hasattr(result, "reciprocal") else result.ratio
        edge = (
            sum(v for k, v in zip(result.orders, result.energy_fractions, strict=True) if k >= n)
            > control.work
        )
        row = _row(orders, value, prior, "spectrum", edge)
        row["equilibrium_orders"] = list(retained)
        row["quantity"] = "reciprocal" if hasattr(result, "reciprocal") else "stability_ratio"
        return row

    (_, result), history = refine(_cutoffs(control), evaluate, compare)
    checks = (
        [report.history[-1]]
        if report and report.limits.guard >= control.guard
        else _state_check(state, control)
    )
    history[-1]["equilibria"] = checks
    if result._space and result._space.knots:
        row = history[-1]
        if len(history) > 1:
            prior = history[-2]["orders"]
            added = set(row["orders"]) - set(prior)
            repeat = state.model.repeats
            row["growth"] = len({n % repeat for n in added}) == repeat
        _mode_guard(row, state, result, control)
    proof = _report(history, control)
    enriched = bool(checks and checks[-1]["basis"]["knots"])
    if (
        (not enriched and result.equilibrium_residual > control.force)
        or (report and not report.resolved)
        or not all(passed(check, control) for check in checks)
    ):
        proof = replace(proof, status=Status.UNRESOLVED_EQUILIBRIUM)
        history[-1].update(**label(history[-1]["estimate"], "equilibrium"))
        for output in history[-1]["outputs"]:
            output.update(status="equilibrium", **label(output["estimate"], "equilibrium"))
    return replace(result, convergence=proof)


def _state_check(state, control):
    if state is None or state.model.orders == (0,):
        return []
    base = state.model.base
    stride, counts, _ = symmetry(base, state.loads)
    repeat = gcd(*state.model.orders, stride)
    upper = state.model.orders[-1] + max(control.guard, (len(state.model.orders) - 1) // 2) * repeat
    expanded = tuple(sorted(set(range(0, upper + 1, repeat)) | counts))
    return [evidence(state, expanded)]


def _stage_guard(row, state, result, options, control):
    """Check both sides of a graph eigenpair in a wider constrained work norm.

    Transfer the ring and interior motions before rebuilding the compatible
    endpoint slopes. Keep the same signed test direction for a frozen pencil.
    """
    from tensyl.shells.analysis._spectrum import Spectrum
    from tensyl.shells.analysis._stage_path import _linearization
    from tensyl.shells.analysis.capability import Path
    from tensyl.shells.drawing.loads import Case
    from tensyl.shells.system._spans import full_solve

    old = state.model
    stop = old.orders[-1]
    trial = tuple(range(stop + max(control.guard, stop // 3) + 1))
    wide = old.fourier(trial)
    before = Spectrum(state).block(0)
    T, _ = wide.coordinates.restriction(wide.space.constraints, wide.boundary.check(state.case))
    if result.method == "linear":
        path = Path(wide, result.test, options["preload"], options["preload_loads"])
        zero, pair = _linearization(path, path.solve(0.0))
        h = 5.0e-4
        plus, minus = pair(h)
        K = zero.block(0).K + (result.prediction / path.scale) * (
            plus.block(0).K - minus.block(0).K
        ) / (2 * h)
    else:
        q = wide.space.transfer(old.space, state.q)
        e = wide._evaluate(q, state.case, wide._applied(state.case, state.loads))
        K = T.T @ e.tangent @ T
    zeros = np.zeros((wide.coordinates.size, wide.width))
    ref = wide._evaluate(zeros, Case(name="elastic"), zeros, linear=True)
    A = (T.T @ ref.tangent @ T).tocsc()
    errors = []
    for mode in result.modes:
        for motion, operator in ((mode.right, K), (mode.left, K.getH())):
            full = (before.T @ motion).reshape(state.q.shape)
            lifted = wide.space.transfer(old.space, full)
            x = (T.T @ lifted.ravel()) / np.asarray(T.power(2).sum(axis=0)).ravel()
            residual = operator @ x
            energy = float(np.vdot(x, A @ x).real)
            work = float(np.vdot(residual, full_solve(A, residual)).real)
            if not (energy > 0 and work >= 0):
                raise ArithmeticError("Invalid reference work on a transferred mode.")
            errors.append(float(np.sqrt(work / energy)))
    row.update(mode_residual=max(errors), mode_tests=list(trial), mode_errors=errors)


def capability(model, test, control, options):
    """Recheck the preload, all intervening samples and the bracket on each space."""
    from tensyl.shells.analysis._stage_path import search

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

    def evaluate(n, previous, index):
        orders = tuple(range(n + 1))
        checks = []
        current = (
            model.fourier(orders, enrichment=control.enrichment, loads=actions)
            if coupled
            else model
        )
        settings = options.copy()
        if index and settings["method"] == "nonlinear":
            settings["steps"] *= 2
        result = search(current, test, orders=orders, audit=_audit(checks, control), **settings)
        return orders, current, result, checks

    def compare(n, sample, prior):
        orders, current, result, checks = sample
        edge = bool({"order_at_search_boundary", "coupled_basis_edge"} & set(result.findings))
        estimate = result.prediction if result.method == "linear" else result.critical
        row = _row(orders, estimate, prior, result.status, edge)
        row.update(
            bracket=result.bracket,
            bound=result.bound,
            sample_count=len(result.history),
            rejected=[dict(factor=f, diagnostic=msg) for f, msg in result.rejected],
            governing_orders=[
                m.order
                if m.order is not None
                else m.orders[
                    int(np.argmax(np.linalg.norm(m.amplitude[:, : len(m.orders)], axis=0)))
                ]
                for m in result.modes
            ],
            repeat=symmetry(model, actions)[0] or 1,
            mode_residual=max((m.residual for m in result.modes), default=0.0),
            mode_unique=len(result.modes) == 1 and not result.modes[0].clustered,
        )
        point = result.event or result.last_stable
        if point is not None:
            state = point.state
            row["equilibrium_orders"] = list(state.model.orders)
            if coupled:
                row["equilibria"] = checks
                if current.space.knots and prior is not None:
                    stride = symmetry(model, actions)[0] or 1
                    added = orders[len(prior["orders"]) :]
                    families = {min(n % stride, (-n) % stride) for n in added}
                    row["growth"] = len(families) == stride // 2 + 1
                    if result.modes:
                        try:
                            _stage_guard(row, state, result, options, control)
                        except (ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
                            row.update(edge=True, mode_diagnostic=str(exc))
                if result.method == "linear" and state.model.restraint is None:
                    from tensyl.shells.analysis.capability import Path

                    path = Path(state.model, test, options["preload"], loads)
                    case, applied = path.at(1.0)
                    trial = state.model.solve(case, loads=applied, geometry="linear")
                    row["equilibria"].extend(_state_check(trial, control))
        return row

    (_, _, result, _), history = refine(
        _cutoffs(control, required, coupled=coupled),
        evaluate,
        compare,
        stop=lambda row: row.outcome in ("unresolved", "invalid_inventory"),
    )
    result.convergence = _report(history, control)
    if not result.convergence.resolved and result.status not in (
        "invalid_inventory",
        "unresolved",
        "unstable_preload",
    ):
        result.findings.append("harmonic_" + result.convergence.status)
        result.diagnostic = "Inspect the last estimate and enlarge the angular search."
        result.status = Status.UNRESOLVED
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
    return base.fourier(
        orders=range(0, stop + 1, stride), enrichment=control.enrichment, loads=loads
    )


def path_check(base, increment, control, options, orders, required_factor=None):
    control = limits(control)
    loads = (*options["loads"], *options["preload_loads"])
    stride, _, required = symmetry(base, loads)
    if orders is not None:
        requested = tuple(sorted(orders))
        if not requested:
            raise ValueError("Choose at least one trial order.")
        windows = [(max(requested), requested)]
    else:
        minimum = max(stride, *required) if required else stride
        windows = [(n, tuple(range(n + 1))) for n in _cutoffs(control, minimum)]
    return _paths(
        lambda n: _basis(base, loads, control, n),
        increment,
        control,
        options,
        required_factor,
        windows,
        explicit=orders is not None,
    )


def fixed_path(model, increment, accuracy, options, required_factor=None):
    """Enlarge all perturbation families on a prescribed equilibrium basis."""
    control = limits(accuracy)
    windows = [(n, tuple(sorted(set(range(n + 1)) | set(model.orders)))) for n in _cutoffs(control)]
    return _paths(
        lambda n: model, increment, control, options, required_factor, windows, fixed=True
    )


def _paths(prepare, increment, control, options, required, windows, *, fixed=False, explicit=False):
    from tensyl.shells.analysis._coupled_path import scan
    from tensyl.shells.analysis.stability import search

    progress(required, options["max_factor"])

    def evaluate(window, previous, index):
        n, orders = window
        model = prepare(n)
        settings = dict(options, intervals=options["intervals"] * 2**index)
        if required is not None and not explicit:
            settings["max_factor"] = required
        checks = []
        if model.coupled:
            if not fixed:
                settings.update(
                    cyclic=model.repeats > 1,
                    equilibrium_tolerance=control.force,
                    angles=None,
                    solver="direct",
                )
            result = scan(
                model,
                increment,
                orders=orders,
                audit=None if explicit else _audit(checks, control),
                **settings,
            )
            edge = bool(result.upper_check) and result.upper_check.dominant_order >= n
        else:
            settings.pop("loads")
            settings.pop("preload_loads")
            result = search(model, increment, orders=orders, **settings)
            edge = any(m.order == n for m in result.modes)
        return result, model, checks, edge

    if explicit:
        result, _, _, _ = evaluate(windows[0], None, 0)
        return replace(result, required_factor=required)

    def compare(window, current, prior):
        _, trial = window
        result, model, checks, edge = current
        row = _row(trial, result.factor, prior, result.status, edge)
        _record_path(row, result, checks)
        if prior and model.space and model.space.knots:
            if (witness := getattr(result, "upper_check", None)) is not None:
                _mode_guard(row, result.upper_state, witness, control)
            row["growth"] = len(trial) - len(prior["orders"]) >= model.space.repeat
        row["equilibrium_orders"] = list(model.orders)
        return row

    (result, _, _, _), history = refine(windows, evaluate, compare)
    return replace(result, convergence=_report(history, control), required_factor=required)


def trace_check(base, increment, control, options):
    from tensyl.shells.analysis.continuation import trace

    control = limits(control)
    loads = (*options["loads"], *options["preload_loads"])
    stride, _, required = symmetry(base, loads)
    if not stride and not loads:
        return trace(base, increment, **options)
    stride = stride or 1
    cap = min(control.max_order // stride, control.max_pairs)
    windows = sorted({max(1, cap // 2, max(required, default=0) // stride), cap})

    def evaluate(count, previous, index):
        model = _basis(base, loads, control, count * stride)
        return model, replace(
            model.trace(increment, **options), _prior=previous[1] if previous else None
        )

    def compare(count, current, prior):
        model, path = current
        row = _row(
            model.orders,
            path.turns[0].factor if path.turns else path.points[-1].factor,
            prior,
            path.status,
            path.status == "step_too_small",
        )
        row["equilibrium_orders"] = list(model.orders)
        row["equilibria"] = [
            dict(factor=p.factor, **check)
            for p in (*path.points, *path.turns)
            for check in _state_check(p.solution(), control)
        ]
        return row

    (_, path), history = refine(windows, evaluate, compare)
    return replace(path, convergence=_report(history, control))


def traced_loss(path, control, angles, rtol, equilibrium_tolerance, cyclic):
    """Independently enlarge perturbations and recheck all accepted points and subdivisions."""
    from tensyl.shells.analysis.path_stability import first_loss

    def evaluate(n, previous, index):
        current = path._prior if n != control.max_order and path._prior else path
        model = current.points[0]._branch.model
        retained = getattr(model, "orders", (0,))
        trial = tuple(sorted(set(range(n + 1)) | set(retained)))
        checks = []
        result = first_loss(
            current,
            trial,
            angles,
            rtol,
            equilibrium_tolerance,
            cyclic,
            audit=_audit(checks, control),
        )
        return result, model, trial, checks, retained

    def compare(n, point, prior):
        result, model, trial, checks, retained = point
        row = _row(
            trial,
            result.factor,
            prior,
            result.status,
            any(getattr(m, "order", getattr(m, "dominant_order", None)) == n for m in result.modes),
        )
        row.update(
            equilibria=checks,
            equilibrium_orders=list(retained),
            sample_count=len(result.samples),
            bracket=(result.before.factor, result.after.factor) if result.after else None,
            mode_order=result.order,
            mode_unique=result.order is not None,
        )
        if prior and getattr(model, "space", None) and model.space.knots:
            if result.after:
                errors = []
                for mode in result.modes:
                    _mode_guard(row, result.after.solution(), mode, control)
                    errors.append(row["mode_residual"])
                if errors:
                    row.update(mode_errors=errors, mode_residual=max(errors))
            row["growth"] = len(trial) - len(prior["orders"]) >= model.repeats
        return row

    (result, _, _, _, _), history = refine(_cutoffs(control), evaluate, compare)
    proof = _report(history, control)
    if path.convergence and not path.convergence.resolved:
        # A strict warning beyond the first crossing still belongs to the
        # path. Keep the separate first-loss check on its audited samples.
        if path.convergence.history[-1].get("quality") != "settled":
            history[-1].update(**label(history[-1]["estimate"], "equilibrium"))
            for reading in history[-1]["outputs"]:
                reading.update(status="equilibrium", **label(reading["estimate"], "equilibrium"))
        proof = replace(proof, status=Status.UNRESOLVED_EQUILIBRIUM)
    return replace(result, convergence=proof)
