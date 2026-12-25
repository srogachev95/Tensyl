"""Accuracy controls shared by angular equilibrium and stability searches."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from math import gcd

import numpy as np

from tensyl.core._validation import positive_number
from tensyl.shells.analysis.refine import refine
from tensyl.shells.results.evidence import Evidence, Status
from tensyl.shells.results.sizing import balanced, compare, in_transition, label, pair_reason


@dataclass(frozen=True, slots=True, kw_only=True)
class Accuracy:
    """Finite screening limits at fixed meridian mesh and fixed wall drawing.

    max_order bounds wave number. max_pairs bounds the number of positive
    orders in a coupled solve. guard adds waves to the residual test only.
    force and motion are relative amplitudes. work is a fraction of the
    reference elastic energy. stability limits drift of the critical load.
    These are numerical screening defaults, independent of allowables.
    """

    enrichment: str = "auto"
    output: float = 0.005
    max_order: int = 48
    max_pairs: int = 12
    min_pairs: int = 1
    guard: int = 2
    force: float = 1e-3
    motion: float = 1e-3
    work: float = 1e-4
    stability: float = 5e-3

    def __post_init__(self):
        if self.enrichment not in ("auto", "off", "fixed"):
            raise ValueError("Choose auto, fixed or off for enrichment.")
        for name in ("max_order", "max_pairs", "min_pairs", "guard"):
            n = getattr(self, name)
            if type(n) is not int or n < 1:
                raise ValueError(f"Choose a positive integer for {name}.")
        if self.min_pairs > self.max_pairs:
            raise ValueError("Set min_pairs at or below max_pairs.")
        for name in ("force", "motion", "work", "stability", "output"):
            if positive_number(getattr(self, name), name=name) >= 1:
                raise ValueError(f"Use {name} below one.")


@dataclass(frozen=True, slots=True)
class Convergence:
    """Evidence for the selected Fourier space. Guard orders are tests only."""

    status: Status
    orders: tuple[int, ...]
    history: tuple[Evidence, ...]
    limits: Accuracy
    diagnostic: str = ""
    # Element-local displacements already include the nonlinear joint map.
    # No reference to the preceding solution, tangent or factorization.
    _previous: tuple | None = field(default=None, repr=False, compare=False)

    @property
    def resolved(self):
        return self.status == "resolved_on_mesh"

    @property
    def complete(self):
        """Common checks and every requested reading passed at this level."""
        return self.resolved and all(
            r["status"] == "resolved" for r in self.history[-1].get("outputs", ())
        )

    def quantity(self, name):
        """Return the last check, keeping an unchecked value distinct."""
        for r in self.history[-1].get("outputs", ()):
            if r["name"] == name:
                return r
        return dict(name=name, status="unchecked", **label(None, "unchecked"))

    def outputs(self):
        """One row per requested output and refinement level."""
        import polars as pl

        return pl.DataFrame(
            [
                dict(level=i, orders=h["orders"], **r)
                for i, h in enumerate(self.history)
                for r in h.get("outputs", ())
            ],
            infer_schema_length=None,
        )

    def table(self):
        import polars as pl

        return pl.DataFrame([r.to_dict() for r in self.history], infer_schema_length=None)


def limits(value):
    if value is None:
        return Accuracy()
    if not isinstance(value, Accuracy):
        raise TypeError("Supply ts.Accuracy for harmonic selection.")
    return value


def symmetry(base, loads):
    counts = {b.count for b in base.assembly.region_map.values()}
    if base.is_graph:
        counts.update(law.pattern.count for _, _, law in base.coordinates.pads)
    required = set()
    for action in loads:
        if getattr(action, "pattern", None) is not None:
            counts.add(action.pattern.count)
        elif getattr(action, "order", 0):
            required.add(action.order)
        elif hasattr(action, "_ring") and action._ring(1.0).order:
            required.add(action._ring(1.0).order)
    return gcd(*counts, *required), counts, required


def _lift(state, space):
    a = state.q if state.model.is_graph else state._q.reshape(-1, state.model.width)
    return space.transfer(state.model.space, a)


def _chain(state, trial, q):
    from tensyl.shells.element import _harmonics

    base = state.model.base
    m = base._mesh
    residual = trial._imbalance
    correction = trial.metric.expand(trial.metric.adjoint(residual))

    def work(y):
        local = y[m.indices].reshape(len(m.indices), -1)
        f = _harmonics.product(
            np.zeros_like(local),
            local,
            *trial.space.args(base._args(state.case, 0.0)),
            phi=trial.phi,
        )
        return float(np.sum(f * local))

    groups = {key: np.unique(m.indices[span]) for key, span in m.spans.items()}
    return residual, correction, work, base._scale, groups, trial.force_scale


def _stage(state, model, q):
    from tensyl.shells.drawing.loads import Case
    from tensyl.shells.system._spans import full_solve, reduce_field

    case = state.case
    c = model.coordinates
    imposed = model._applied(case, state.loads)
    T, _ = c.restriction(model.space.constraints, model.boundary.check(case))
    zero = np.zeros_like(q)
    linear = state.geometry == "linear"
    trial = model._evaluate(zero if linear else q, case, imposed, linear=linear)
    imbalance = trial.residual
    if linear:
        imbalance = imbalance + trial.tangent @ q.ravel()
    free = T.T @ imbalance
    residual = (T @ reduce_field(T, imbalance)).reshape(q.shape)
    ref = model._evaluate(zero, Case(name="elastic"), zero, linear=True).tangent
    correction = (T @ full_solve((T.T @ ref @ T).tocsc(), free)).reshape(q.shape)

    def work(y):
        return float(y.ravel() @ (ref @ y.ravel()))

    length = max(model.assembly.length, np.max(model._mesh.nodes[:, 1]))
    scale = c.metric(1)
    groups = {}
    for (ring, end), ids in zip(c.names, c.rows, strict=True):
        groups[f"{ring}/{end}"] = ids
    for name, span in model._mesh.spans.items():
        groups[name] = np.flatnonzero(np.isin(c.raw, model._mesh.indices[span]))
    force = max(
        np.linalg.norm(model.restraint.force / scale[:, None], axis=1).max()
        if model.restraint
        else 0.0,
        np.linalg.norm(imposed / scale[:, None]),
        np.linalg.norm(trial.work.force[::2], axis=1).max(),
        abs(case.delta_temperature) * np.max(abs(model._mesh.thermal[:, :3])) * length,
    )
    return residual, correction, work, scale, groups, force


def _site(model, index):
    """Identify a coefficient row in the original drawing, including a shared ring."""
    base = model.base
    mesh = base._mesh
    if model.is_graph:
        coordinates = model.coordinates
        if index >= coordinates.boundary:
            i, slot = np.argwhere(coordinates.rows == index)[0]
            ring, end = coordinates.names[i]
            part, side = end.rsplit(".", 1)
            components = (
                "axial",
                "radial",
                "circumferential",
                "rotation",
                "relative_axial",
                "relative_radial",
                "relative_circumferential",
                "relative_rotation",
                "stretch",
                "shear",
            )
            return dict(part=part, u=float(side == "end"), component=components[slot], ring=ring)
        index = coordinates.raw[index]
    element, slot = np.argwhere(mesh.indices == index)[0]
    name = next(k for k, s in mesh.spans.items() if s.start <= element < s.stop)
    node = element - mesh.spans[name].start + slot // 6
    u = base.assembly.parts[name].stations[node]
    component = (
        "axial",
        "axial_slope",
        "radial",
        "radial_slope",
        "circumferential",
        "circumferential_slope",
    )[slot % 6]
    return dict(part=name, u=float(u), component=component, ring=None)


def _motion_site(model, values, norm, floor, amplitude, scale):
    """Same part normalization as the motion check, with its governing coordinate."""
    peak = -1.0
    index = 0
    denominator = floor
    owner = "assembly"
    for key, ids in values.items():
        if not len(ids):
            continue
        j = int(ids[amplitude[ids].argmax()])
        ref = max(floor, float(norm[ids].max()))
        ratio = float(amplitude[j] / ref)
        if ratio > peak:
            peak, index, denominator, owner = ratio, j, ref, key
    # Symmetric ends can exchange the maximum at solver precision. Keep
    # numerical ties in the governing group without assuming any symmetry.
    ids = values[owner]
    ties = []
    if peak > 0:
        equal = np.isclose(
            amplitude[ids], amplitude[index], atol=0.0, rtol=np.sqrt(np.finfo(float).eps)
        )
        ties = ids[equal & (ids != index)].tolist()
    return dict(
        **_site(model, index),
        tied_indices=ties,
        owner=owner,
        index=index,
        scale=float(scale[index]),
        reference=denominator,
        scaled=float(amplitude[index]),
        ratio=peak,
    )


def evidence(state, orders, previous=None):
    """Free imbalance, elastic correction and change from the preceding basis.

    Use the unloaded positive elastic operator as a norm, including the
    attachment springs on graphs. A chain uses the uniform panel metric
    from TrialSpace. Weight rotations by length and moments by its inverse.
    """
    from tensyl.shells.analysis._matrix_free import TrialSpace

    stage = state.model.is_graph
    trial = state.model.fourier(orders) if stage else TrialSpace(state, orders)
    space = trial.space
    q = _lift(state, space)
    evaluate = _stage if stage else _chain
    r, d, energy, scale, groups, force = evaluate(state, trial, q)
    delta = np.zeros_like(q) if previous is None else q - _lift(previous, space)

    def size(a):
        return np.linalg.norm(a, axis=1) * scale

    norm = size(q)
    predicted, observed = size(d), size(delta)
    change = np.maximum(predicted, observed)
    scaled = r / scale[:, None]
    waves = np.column_stack(
        [
            abs(scaled[:, 0]),
            np.linalg.norm(scaled[:, 1 : space.core].reshape(len(q), -1, 2), axis=2),
        ]
    )
    tail = np.linalg.norm(scaled[:, space.core :], axis=1)
    balance = np.maximum(np.max(waves, axis=1), tail)
    tiny = np.finfo(float).tiny
    # Suppress ratios of roundoff at a motionless restraint. No
    # dimensional force or length is assumed for the floor.
    floor = max(tiny, float(norm.max()) * np.sqrt(np.finfo(float).eps))
    den = max(force, tiny)
    values = {"assembly": np.arange(len(q)), **groups}
    motion = {
        key: float(np.max(change[ids], initial=0) / max(floor, np.max(norm[ids], initial=0)))
        for key, ids in values.items()
    }
    forces = {key: float(np.max(balance[ids], initial=0) / den) for key, ids in values.items()}
    ref = energy(q)
    corrections = (energy(d), energy(delta))
    if ref < 0 or any(v < 0 or not np.isfinite(v) for v in corrections):
        raise ArithmeticError("Reference correction work is not positive.")
    work = max(corrections) / max(tiny, ref)
    peak = int(np.argmax(waves.max(axis=0)))
    retained = np.isin(orders, state.model.orders)
    visible = float(np.max(waves[:, retained]) / den)
    shared = (
        max(visible, float(state.residual))
        if space.knots
        else max(float(state.residual), forces["assembly"])
    )
    # Group cosine and sine before choosing a new order. In a coupled
    # reference the individual virtual works can have opposite signs.
    # Their magnitudes guide selection only. The test above uses the
    # full positive quadratic form including every cross term.
    contribution = np.sum(r * d, axis=0)
    pairs = np.abs(contribution[1:].reshape(-1, 2).sum(axis=1))
    omitted = [j for j, n in enumerate(orders[1:]) if n not in state.model.orders]
    priority = max(omitted, key=pairs.__getitem__) if omitted else None
    return Evidence(
        orders=list(state.model.orders),
        checked=list(orders),
        residual=state.residual,
        worst_order=orders[peak],
        edge_force=float(max(tail) / den),
        balance=shared,
        basis=state.model.space.record(),
        test_basis=space.record(),
        work_order=orders[priority + 1] if priority is not None and pairs[priority] else None,
        force=forces["assembly"],
        motion=max(motion.values()),
        predicted=_motion_site(state.model, values, norm, floor, predicted, scale),
        observed=(
            _motion_site(state.model, values, norm, floor, observed, scale)
            if previous is not None
            else None
        ),
        work=float(work),
        locations={k: dict(force=forces[k], motion=motion[k]) for k in values},
    )


def passed(row, accuracy):
    """Strict check for derivative and other whole-field consumers."""
    return balanced(row, accuracy) and row["motion"] <= accuracy.motion


def _peak_pair(probe, state, previous):
    """Use the finer physical reporting grid on both fields, then densify it."""
    from tensyl.shells.results.sampling import _sampling

    _, _, theta = _sampling(state, probe.part, probe.samples_per_element, probe.angles)
    common = replace(probe, angles=len(theta))
    value, where = common.find(state)
    old, before = common.find(previous)
    dense = replace(
        common, angles=2 * len(theta), samples_per_element=2 * probe.samples_per_element - 1
    )
    finer, fine_site = dense.find(state)
    switched = any(
        (site.member, site.fiber) != (where.member, where.fiber) for site in (before, fine_site)
    )
    cross = max(abs(where(previous) - value), abs(before(state) - old))
    return (
        value,
        where,
        old,
        dict(sampling=abs(finer - value), switched=switched, cross_change=cross),
        (before, fine_site),
    )


def readings(state, probes, absolute, control, previous, common):
    """Preserve an edge warning separately from the numerical comparison."""
    from tensyl.shells.results.probe import Peak
    from tensyl.walls.state import MissingFeature

    rows = []
    for name, probe in probes.items():
        details = {}
        sites = ()
        try:
            if isinstance(probe, Peak) and previous is not None:
                value, where, old, details, sites = _peak_pair(probe, state, previous)
            elif isinstance(probe, Peak):
                value, where = probe.find(state)
                old = None
            else:
                value, where = float(probe(state)), probe
                old = float(probe(previous)) if previous is not None else None
        except MissingFeature as exc:
            rows.append(
                dict(
                    name=name,
                    case=state.case.name,
                    location=repr(probe),
                    estimate=None,
                    status="missing",
                    numerical="missing",
                    edge_transition=False,
                    diagnostic=str(exc),
                    **label(None, "missing"),
                )
            )
            continue
        edge = getattr(where, "quantity", None) not in (
            "axial",
            "radial",
            "circumferential",
        ) and any(
            hasattr(site, "theta") and in_transition(state.model.space, site.theta)
            for site in (where, *sites)
        )
        result = compare(
            value, old, control.output, absolute.get(name, 0.0), common, edge=edge, **details
        )
        rows.append(
            dict(
                name=name,
                case=state.case.name,
                absolute=absolute.get(name, 0.0),
                location=repr(where),
                previous_location=repr(sites[0]) if sites else None,
                **result,
            )
        )
    return rows


def _sizes(cap: int, required: int):
    size = min(cap, max(2, required))
    while size < cap:
        yield size
        size = min(cap, 2 * size)
    yield cap


def _basis(size, previous, candidates, required):
    """Keep the prior space. Add its worst force and work orders first."""
    retained = set(required)
    if previous is not None:
        retained.update(previous.orders[1:])
        for n in (previous["worst_order"], previous["work_order"]):
            if len(retained) < size and n in candidates:
                retained.add(n)
    for n in candidates:
        if len(retained) >= size:
            break
        retained.add(n)
    return (0, *sorted(retained))


def _initial(start, fixed, options):
    if start is None or options.get("steps", 1) > 1 or options.get("geometry") == "linear":
        return None
    if not set(start.model.orders) <= set(fixed.orders):
        return None
    if fixed.is_graph:
        # Reuse motion only. Recompute all forces, liquid levels and stiffnesses.
        return replace(start, model=fixed, q=_lift(start, fixed.space))
    return start


def _selection(base, loads, control, seed):
    repeat, counts, required = symmetry(base, loads)
    repeat = repeat or 1
    if max(required, default=0) > control.max_order or len(required) > control.max_pairs:
        raise ValueError("Raise max_order and max_pairs to include the specified harmonic loads.")
    stage = base.is_graph
    if (
        seed is not None
        and seed.model.base is not base
        and not (stage and seed.model.coordinates is base.coordinates)
    ):
        raise ValueError("Warm starts need the same prepared model.")

    if repeat > control.max_order:
        repeat = 1
    candidates = range(repeat, control.max_order + 1, repeat)
    cap = min(len(candidates), control.max_pairs)
    return repeat, counts, required, candidates, cap


def automatic(base, case, loads, accuracy, **options):
    """Grow a nested symmetry-compatible basis. Reapply all physical loads."""
    from tensyl.shells.drawing.loads import ConvergenceError

    control = limits(accuracy)
    probes = options.pop("probes", None) or {}
    absolute = options.pop("absolute", None) or {}
    if set(absolute) - probes.keys() or any(not np.isfinite(v) or v < 0 for v in absolute.values()):
        raise ValueError("Use finite nonnegative absolute tolerances for requested probes.")
    snapshot = None
    warning_retry = False
    loads = tuple(loads)
    seed = options.pop("initial", None)
    repeat, counts, required, candidates, cap = _selection(base, loads, control, seed)
    failure = None

    def evaluate(size, prior, index):
        nonlocal failure
        previous = prior[0] if prior is not None else None
        basis = _basis(size, prior[1] if prior is not None else None, candidates, required)
        end = max(basis) + repeat * (max(control.guard, size // 2) + 1)
        trial = tuple(sorted(set(basis) | counts | set(range(repeat, end, repeat))))
        fixed = base.fourier(orders=basis, enrichment=control.enrichment, loads=loads)
        try:
            start = _initial(previous or seed, fixed, options)
            state = fixed.solve(case, loads=loads, initial=start, **options)
            return state, evidence(state, trial, previous)
        except (ArithmeticError, ConvergenceError, np.linalg.LinAlgError) as exc:
            if previous is None:
                raise
            failure = str(exc)
            return None

    last_state = None

    def compare(size, sample, prior):
        nonlocal snapshot, last_state
        state, row = sample
        common = pair_reason(row, prior, control)
        row["comparison"] = common
        row["outputs"] = readings(state, probes, absolute, control, last_state, common)
        if last_state is not None:
            snapshot = (last_state.model.space, last_state._local().copy())
        last_state = state
        return row

    def stop(row):
        nonlocal warning_retry
        if (
            snapshot is None
            or len(row.orders) - 1 < control.min_pairs
            or not balanced(row, control)
        ):
            return False
        if any(
            not r["edge_transition"] and r["numerical"] in ("changing", "peak_switch")
            for r in row["outputs"]
        ):
            return False
        if row["comparison"] == "fresh_warning" and not warning_retry:
            warning_retry = True
            return False
        return True

    (state, row), history = refine(_sizes(cap, len(required)), evaluate, compare, stop=stop)
    status = (
        Status.RESOLVED_ON_MESH if len(history) > 1 and passed(row, control) else Status.ORDER_LIMIT
    )
    if failure is not None:
        status = Status.SOLVER_LIMIT
        for output in row["outputs"]:
            if output["estimate"] is not None:
                output.update(status=status, numerical=status, **label(output["estimate"], status))
    return replace(
        state,
        convergence=Convergence(
            status, state.model.orders, tuple(history), control, failure or "", snapshot
        ),
    )
