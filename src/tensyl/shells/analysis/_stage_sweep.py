"""Stream repeated stage studies in stable drawing coordinates."""

from __future__ import annotations

from itertools import batched

import numpy as np

from tensyl.shells.analysis.capability import path_evidence, search_reading
from tensyl.shells.analysis.coupled import AngularCache
from tensyl.shells.analysis.matrix_free import CoupledTangent
from tensyl.shells.analysis.population import _check_index
from tensyl.shells.analysis.prestress import predict
from tensyl.shells.drawing.loads import Case
from tensyl.shells.results.probe import readings


def frozen(gauges, prepare, case, orders, read):
    """Read one quantity per frozen landed design, in the supplied order.

    prepare builds a fixed-order model from one gauge. Keep only the
    last set of family starts between designs. A failed equilibrium or
    a changed basis cannot seed the next search.
    """
    trial = tuple(orders)
    starts = {}
    out = [None] * len(gauges)
    with AngularCache().activate():
        for j in np.argsort(gauges, kind="stable"):
            state = prepare(gauges[j]).solve(case, geometry="linear")
            check = predict(state, trial, None, 1e-5, 1200, 1e-5, starts=starts)
            out[j] = read(check)
    return out


def chunks(
    self,
    cases=None,
    *,
    test=None,
    probes=None,
    loads=None,
    size=32,
    candidates=None,
    start=0,
    stop=None,
    **options,
):
    """Run service cases or capability tests. The selected input order is preserved."""
    import polars as pl

    ids, cases, loads = _selection(self, cases, loads, size, candidates, start, stop)
    probes = probes or {}
    trial = options.pop("orders", None) if test is None else None
    if trial is not None:
        trial = tuple(trial)
    if options.get("orders") is not None:
        options["orders"] = tuple(options["orders"])
    cache = AngularCache()
    previous = {}
    for group in batched(ids, size):
        batch = self._batch(np.asarray(group))
        sequence = _sequence(self.model, batch)
        columns = batch.columns()
        with cache.activate():
            out = [[] for _ in group]
            for j in sequence:
                i = group[j]
                model = None
                for case in cases:
                    data = _row(columns, j, case, probes, trial, test, options)
                    out[j].append(data)
                    if not data["valid"]:
                        continue
                    try:
                        if model is None:
                            model = self.design(i)
                        f = loads.get(case.name, ())
                        if test is None:
                            state = _service(model, case, f, probes, options, data)
                        else:
                            state = _test(model, test, case, f, options, data)
                        if state is not None:
                            _read(data, state, probes, trial, previous)
                    except (
                        ArithmeticError,
                        RuntimeError,
                        KeyError,
                        ValueError,
                        np.linalg.LinAlgError,
                    ) as exc:
                        data.update(status="error", diagnostic=str(exc), converged=False)
        # Exit the cache before the caller receives a chunk.
        rows = [row for design in out for row in design]
        yield pl.DataFrame(rows, infer_schema_length=None, nan_to_null=True)


def _sequence(model, batch):
    if model.is_graph or not model.assembly.patterned:
        return range(len(batch.ids))
    if np.isfinite(batch.mass).any():
        return np.argsort(batch.mass, kind="stable")
    # A material without density still has a physical gauge. A fixed
    # skin on one part must not hide a varying gauge on another.
    for name in ("thickness", "skin_thickness"):
        for part in batch.parts.values():
            gauge = part.dimensions.get(name)
            if gauge is not None:
                valid = gauge[batch.error == ""]
                if valid.size and np.any(valid != valid[0]):
                    return np.argsort(gauge, kind="stable")
    return range(len(batch.ids))


def _row(columns, j, case, probes, trial, test, options):
    reserved = {
        "force",
        "motion",
        "work",
        "harmonic_status",
        "equilibrium_orders",
        "angular_levels",
        "checked",
        "knots",
        "columns",
    }
    data = {key: v[j] for key, v in columns.items()}
    data.update(
        case=case.name,
        converged=False,
        status="invalid",
        iterations=None,
        residual=None,
        positive_definite=None,
    )
    if trial is not None:
        data.update(checked_orders=[], nonpositive_orders=None, orders_positive=None)
    if test is not None:
        data.update(
            critical=None,
            prediction=None,
            bound=None,
            stable=None,
            orders=[],
            findings=[],
            rejected=0,
            method=options.get("method", "nonlinear"),
        )
    if (set(data) | reserved) & probes.keys():
        raise ValueError("Probe name collides with a result column.")
    for name in probes:
        data[name] = None
    return data


def _service(model, case, f, probes, options, data):
    state = model.solve(case, loads=f, probes=probes, **options)
    report = getattr(state, "convergence", None)
    data.update(
        status="computed" if not report or report.resolved else report.status,
        converged=not report or report.complete,
        equilibrium_orders=list(getattr(state.model, "orders", (0,))),
        harmonic_status=report.status if report else "fixed",
    )
    if report:
        basis = report.history[-1]["basis"]
        data.update(
            columns=basis["columns"],
            knots=basis["knots"],
            angular_levels=len(report.history),
            checked=report.history[-1]["checked"],
        )
        for name in probes:
            evidence = report.quantity(name)
            data[name + ".status"] = evidence["status"]
            data[name + ".delta"] = evidence.get("change")
            for key in (
                "quality",
                "reason",
                "action",
                "previous",
                "absolute",
                "relative_change",
                "cross_change",
                "sampling_change",
                "edge_transition",
                "location",
                "previous_location",
                "diagnostic",
            ):
                data[name + "." + key] = evidence.get(key)
        if report.resolved and not report.complete:
            data.update(status="unresolved_output", diagnostic="unresolved_output")
        data.update({k: report.history[-1][k] for k in ("force", "motion", "work")})
        if not report.resolved:
            data["diagnostic"] = report.diagnostic or report.status
    return state


def _test(model, test, case, f, options, data):
    run = model.capability(test, preload=case, preload_loads=f, **options)
    data.update(
        status=run.status,
        trial_orders=list(run.orders),
        path_evidence=path_evidence(run.convergence),
        **search_reading(run.convergence),
        harmonic_status=run.convergence.status if run.convergence else "fixed",
        diagnostic=run.diagnostic,
        critical=run.critical,
        prediction=run.prediction,
        bound=run.bound,
        bracket=list(run.bracket) if run.bracket else None,
        samples=len(run.history),
        angular_levels=len(run.convergence.history) if run.convergence else 0,
        requirement=run.requirement,
        required=run.required,
        stable=run.last_stable.load if run.last_stable else None,
        orders=[m.order for m in run.modes],
        findings=run.findings,
        rejected=len(run.rejected),
        converged=run.status not in ("invalid_inventory", "unresolved"),
    )
    sample = run.event or run.last_stable
    return sample.state if sample is not None else None


def _read(data, state, probes, trial, previous):
    data.update(
        iterations=state.iterations,
        residual=state.residual,
        positive_definite=state.positive_definite,
    )
    values, peaks = readings(probes, state)
    data.update(values)
    for key, location in peaks.items():
        for axis in ("u", "theta", "fiber", "member", "side"):
            data[f"{key}.{axis}"] = getattr(location, axis)
    if trial is not None:
        check = _stability(state, trial, previous)
        data.update(
            checked_orders=list(check.orders),
            orders_positive=bool(check.ratio > 0)
            if hasattr(check, "ratio")
            else check.positive_definite,
        )
        if hasattr(check, "nonpositive"):
            data["nonpositive_orders"] = list(check.nonpositive)
        elif (
            hasattr(check, "blocks")
            and all(len(group) == 1 for group in check.blocks)
            and check.positive_definite is not None
        ):
            data["nonpositive_orders"] = [
                group[0] for group, ok in zip(check.blocks, check.positive, strict=True) if not ok
            ]
        if getattr(check, "equilibrium_residual", 0) > 1e-5:
            data.update(
                converged=False,
                status="unresolved_equilibrium",
                diagnostic="unresolved_equilibrium",
            )


def _stability(state, trial, previous):
    if state.model.is_graph or not state.model.coupled:
        return state.stability(orders=trial)
    case = state.case.name
    near = previous.get(case)
    op = CoupledTangent(state, trial, None)
    if near is not None and near._space is not op.space:
        near = None
    try:
        check = op.minimum(near=near)
    except ArithmeticError:
        if near is None:
            raise
        check = op.minimum()
    # An iterative residual alone cannot rule out a lower mode. Keep
    # the independent start when the band exceeds the storage limit.
    if (
        check.bound is not None
        and check.equilibrium_residual <= 1e-5
        and (state.convergence is None or state.convergence.resolved)
    ):
        previous[case] = check
    return check


def _selection(self, cases, loads, size, candidates, start, stop):
    if type(size) is not int or size <= 0:
        raise ValueError("Choose a positive integer chunk size.")
    if candidates is None:
        end = len(self) if stop is None else stop
        self._interval(start, end)
        ids = range(start, end)
    else:
        ids = tuple(int(i) if isinstance(i, np.integer) else i for i in candidates)
        if not ids or len(set(ids)) != len(ids) or start or stop is not None:
            raise ValueError("Choose unique candidates or an interval.")
        for i in ids:
            _check_index(i, len(self))
    cases = (
        (Case(name="unloaded"),)
        if cases is None
        else ((cases,) if isinstance(cases, Case) else tuple(cases))
    )
    if not cases or len({c.name for c in cases}) != len(cases):
        raise ValueError("Specify unique case names.")
    loads = loads or {}
    if set(loads) - {c.name for c in cases}:
        raise ValueError("Unknown case in loads.")
    return ids, cases, loads
