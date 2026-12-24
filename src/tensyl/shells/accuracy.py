"""Accuracy controls shared by angular equilibrium and stability searches."""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import gcd

import numpy as np

from tensyl.core._validation import positive_number


@dataclass(frozen=True, slots=True, kw_only=True)
class Accuracy:
    """Finite screening limits at fixed meridian mesh and fixed wall drawing.

    max_order bounds wave number. max_pairs bounds the number of positive
    orders in a coupled solve. guard adds waves to the residual test only.
    force and motion are relative amplitudes. work is a fraction of the
    reference elastic energy. stability limits drift of the critical load.
    These are numerical screening defaults, independent of allowables.
    """

    max_order: int = 48
    max_pairs: int = 12
    guard: int = 2
    force: float = 1e-3
    motion: float = 1e-3
    work: float = 1e-4
    stability: float = 5e-3

    def __post_init__(self):
        for name in ("max_order", "max_pairs", "guard"):
            n = getattr(self, name)
            if type(n) is not int or n < 1:
                raise ValueError(f"Choose a positive integer for {name}.")
        for name in ("force", "motion", "work", "stability"):
            if positive_number(getattr(self, name), name=name) >= 1:
                raise ValueError(f"Use {name} below one.")


@dataclass(frozen=True, slots=True)
class Convergence:
    """Evidence for the selected Fourier space. Guard orders are tests only."""

    status: str
    orders: tuple[int, ...]
    history: tuple[dict, ...]
    limits: Accuracy
    diagnostic: str = ""

    @property
    def resolved(self):
        return self.status == "resolved_on_mesh"

    def table(self):
        import polars as pl

        return pl.DataFrame(self.history, infer_schema_length=None)


def limits(value):
    if value is None:
        return Accuracy()
    if not isinstance(value, Accuracy):
        raise TypeError("Supply ts.Accuracy for harmonic selection.")
    return value


def symmetry(base, loads):
    counts = {b.count for b in base.assembly.region_map.values()}
    if hasattr(base, "coordinates"):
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


def _lift(state, orders):
    from tensyl.shells._harmonics import columns

    a = state.q if hasattr(state, "q") else state._q.reshape(-1, state.model.width)
    out = np.zeros((len(a), 2 * len(orders) - 1))
    out[:, columns(state.model.orders, orders)] = a
    return out


def _chain(state, orders, q):
    from tensyl.shells import _harmonics
    from tensyl.shells._matrix_free import TrialSpace

    trial = TrialSpace(state, orders)
    base = state.model.base
    m = base._mesh
    residual = trial._imbalance
    correction = trial.metric.expand(trial.metric.adjoint(residual))

    def work(y):
        local = y[m.indices].reshape(len(m.indices), -1)
        f = _harmonics.product(
            np.zeros_like(local), local, *base._args(state.case, 0.0), phi=trial.phi
        )
        return float(np.sum(f * local))

    groups = {key: np.unique(m.indices[span]) for key, span in m.spans.items()}
    force = max(
        base._load_scale(state.case),
        float(np.max(abs(state.model._forces(state.case, state.loads)))),
    )
    return residual, correction, work, base._scale, groups, force


def _stage(state, orders, q):
    from tensyl.shells._spans import full_solve
    from tensyl.shells.loads import Case

    model = state.model.fourier(orders)
    case = state.case
    c = model.coordinates
    imposed = model._applied(case, state.loads)
    T, _ = c.restriction(orders, model.boundary.check(case))
    zero = np.zeros_like(q)
    linear = state.geometry == "linear"
    trial = model._evaluate(zero if linear else q, case, imposed, linear=linear)
    imbalance = trial.residual
    if linear:
        imbalance = imbalance + trial.tangent @ q.ravel()
    free = T.T @ imbalance
    residual = (T @ (free / np.asarray(T.power(2).sum(axis=0)).ravel())).reshape(q.shape)
    ref = model._evaluate(zero, Case(name="elastic"), zero, linear=True).tangent
    correction = (T @ full_solve((T.T @ ref @ T).tocsc(), free)).reshape(q.shape)

    def work(y):
        return float(y.ravel() @ (ref @ y.ravel()))

    length = max(model.assembly.length, np.max(model._mesh.nodes[:, 1]))
    scale = np.ones(c.size)
    scale[np.flatnonzero(c.raw % 2)] = length
    groups = {}
    for (ring, end), ids in zip(c.names, c.rows, strict=True):
        scale[ids[[3, 7, 8, 9]]] = length
        groups[f"{ring}/{end}"] = ids
    for name, span in model._mesh.spans.items():
        groups[name] = np.flatnonzero(np.isin(c.raw, model._mesh.indices[span]))
    force = max(
        np.max(abs(model.restraint.force) / scale[:, None]) if model.restraint else 0.0,
        np.max(abs(imposed) / scale[:, None]),
        np.max(abs(trial.work.force[::2])),
        abs(case.delta_temperature) * np.max(abs(model._mesh.thermal[:, :3])) * length,
    )
    return residual, correction, work, scale, groups, force


def evidence(state, orders, previous=None):
    """Free imbalance, elastic correction and change from the preceding basis.

    Use the unloaded positive elastic operator as a norm, including the
    attachment springs on graphs. A chain uses the uniform panel metric
    from TrialSpace. Weight rotations by length and moments by its inverse.
    """
    q = _lift(state, orders)
    evaluate = _stage if hasattr(state, "q") else _chain
    r, d, energy, scale, groups, force = evaluate(state, orders, q)
    delta = np.zeros_like(q) if previous is None else q - _lift(previous, orders)
    norm = np.max(abs(q) * scale[:, None], axis=1)
    change = np.max(np.maximum(abs(d), abs(delta)) * scale[:, None], axis=1)
    balance = np.max(abs(r) / scale[:, None], axis=1)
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
    work = max(0.0, energy(d), energy(delta)) / max(tiny, energy(q))
    peak = int(np.argmax(np.max(abs(r) / scale[:, None], axis=0)))
    # Group cosine and sine before choosing a new order. In a coupled
    # reference the individual virtual works can have opposite signs.
    # Their magnitudes guide selection only. The test above uses the
    # full positive quadratic form including every cross term.
    contribution = np.sum(r * d, axis=0)
    pairs = np.abs(contribution[1:].reshape(-1, 2).sum(axis=1))
    omitted = [j for j, n in enumerate(orders[1:]) if n not in state.model.orders]
    priority = max(omitted, key=pairs.__getitem__) if omitted else None
    return dict(
        orders=list(state.model.orders),
        checked=list(orders),
        residual=state.residual,
        worst_order=orders[(peak + 1) // 2],
        work_order=orders[priority + 1] if priority is not None and pairs[priority] else None,
        force=forces["assembly"],
        motion=max(motion.values()),
        work=float(work),
        locations={k: dict(force=forces[k], motion=motion[k]) for k in values},
    )


def passed(row, accuracy):
    return all(row[k] <= getattr(accuracy, k) for k in ("force", "motion", "work"))


def automatic(base, case, loads, accuracy, **options):
    """Grow a nested symmetry-compatible basis. Reapply all physical loads."""
    from tensyl.shells.loads import ConvergenceError

    control = limits(accuracy)
    loads = tuple(loads)
    repeat, counts, required = symmetry(base, loads)
    repeat = repeat or 1
    if max(required, default=0) > control.max_order or len(required) > control.max_pairs:
        raise ValueError("Raise max_order and max_pairs to include the specified harmonic loads.")
    stage = hasattr(base, "coordinates")
    seed = options.pop("initial", None)
    if (
        seed is not None
        and getattr(seed.model, "base", seed.model) is not base
        and not (stage and seed.model.coordinates is base.coordinates)
    ):
        raise ValueError("Warm starts need the same prepared model.")
    history = []
    previous = None
    status = "order_limit"
    message = ""
    retained = set(required)
    if repeat > control.max_order:
        repeat = 1
    candidates = list(range(repeat, control.max_order + 1, repeat))
    cap = min(len(candidates), control.max_pairs)
    size = min(cap, max(2, len(required)))
    while True:
        for n in candidates:
            if len(retained) >= size:
                break
            retained.add(n)
        basis = (0, *sorted(retained))
        trial = tuple(
            sorted(
                set(basis)
                | counts
                | set(range(repeat, max(basis) + repeat * (control.guard + 1), repeat))
            )
        )
        fixed = base.fourier(orders=basis)
        try:
            start = previous or seed
            if (
                options.get("steps", 1) > 1
                or options.get("geometry") == "linear"
                or (start and not set(getattr(start.model, "orders", ())) <= set(basis))
            ):
                start = None
            if stage and start is not None:
                # Reuse displacement only. Every force, liquid level and
                # stiffness is evaluated again on the enlarged basis.
                start = replace(start, model=fixed, q=_lift(start, basis))
            state = fixed.solve(case, loads=loads, initial=start, **options)
            row = evidence(state, trial, previous)
        except (ArithmeticError, ConvergenceError, np.linalg.LinAlgError) as exc:
            if previous is None:
                raise
            state = previous
            status = "solver_limit"
            message = str(exc)
            break
        history.append(row)
        if passed(row, control) and previous is not None:
            status = "resolved_on_mesh"
            break
        if size >= cap:
            break
        previous = state
        size = min(cap, 2 * size)
        for n in (row["worst_order"], row["work_order"]):
            if len(retained) < size and n in candidates:
                retained.add(n)
    return replace(
        state, convergence=Convergence(status, state.model.orders, tuple(history), control, message)
    )
