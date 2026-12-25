"""Pseudo-arclength continuation for a proportional shell load with fixed restraints.

Dickson, Kelley, Ipsen and Kevrekidis (2007), equations 2.1–2.4.
Use a displacement-weighted hyperplane and the full consistent tangent.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Literal

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import bmat, csc_matrix, diags
from scipy.sparse.linalg import splu

from tensyl.core._validation import positive_number
from tensyl.shells.analysis._coupled_path import _scale
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.analysis.stability import _combine
from tensyl.shells.drawing.loads import Case, ConvergenceError, RingAction
from tensyl.shells.element import _kernel
from tensyl.shells.solve._newton import Equilibrium, controls
from tensyl.shells.system._band import solve
from tensyl.shells.system._fourier import positive
from tensyl.walls.state import _readonly

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.analysis.coupled import HarmonicSolution
    from tensyl.shells.analysis.path_stability import PathBuckling
    from tensyl.shells.results.probe import Peak, Probe
    from tensyl.shells.results.solution import Solution


@dataclass(frozen=True, slots=True, eq=False)
class PathPoint[S: (Solution, HarmonicSolution)]:
    """One equilibrium on the path. load_rate is d(factor)/d(arclength).

    The branch stores the independent coordinates. Materialize the tangent
    and reactions on demand with solution(). A sign change of load_rate
    identifies a turning point along this particular equilibrium branch.
    """

    factor: float
    load_rate: float
    step: float
    iterations: int
    residual: float
    correction: float
    positive_definite: bool
    _x: np.ndarray = field(repr=False)
    _t: np.ndarray = field(repr=False)
    _branch: _Branch = field(repr=False)

    def solution(self) -> S:
        """Rebuild this solved state, including the actual load, reactions and tangent."""
        return self._branch.solution(self)


@dataclass(frozen=True, slots=True, eq=False)
class EquilibriumPath[S: (Solution, HarmonicSolution)]:
    """Ordered equilibria, refined load extrema and rejected predictors."""

    preload: Case
    increment: Case
    displacement_scale: float
    status: Literal["step_limit", "turn_limit", "step_too_small"]
    points: tuple[PathPoint[S], ...] = field(repr=False)
    turns: tuple[PathPoint[S], ...]
    rejected: tuple[tuple[int, float, str], ...] = field(repr=False)

    tolerance: float
    max_iterations: int
    convergence: Convergence | None = None
    _prior: EquilibriumPath | None = field(default=None, repr=False)

    def buckling(
        self,
        *,
        orders: Iterable[int] | None = None,
        accuracy=None,
        angles: int | None = None,
        rtol: float = 1e-4,
        equilibrium_tolerance: float = 1e-5,
        cyclic: bool = False,
    ) -> PathBuckling:
        """Find the first sampled loss on this traced branch.

        Include order zero. Check every accepted equilibrium, then
        bisect in path order to a distance rtol times the local load
        factor. The before and after states may straddle a load maximum.
        Use cyclic=True for a repeated Fourier equilibrium to test each
        phase family. Then angles counts points per equilibrium sector.
        """
        from tensyl.shells.analysis.accuracy import limits
        from tensyl.shells.analysis.path_stability import first_loss

        if orders is None:
            control = limits(accuracy or (self.convergence.limits if self.convergence else None))
            from tensyl.shells.analysis._refinement import traced_loss

            return traced_loss(self, control, angles, rtol, equilibrium_tolerance, cyclic)
        return first_loss(self, orders, angles, rtol, equilibrium_tolerance, cyclic)

    def table(self, probes: Mapping[str, Probe | Peak] | None = None) -> pl.DataFrame:
        """Accepted steps in path order, plus named responses. Point zero is preload."""
        import polars as pl

        from tensyl.shells.results.probe import Peak, Probe, readings

        names = (
            "factor",
            "load_rate",
            "step",
            "iterations",
            "residual",
            "correction",
            "positive_definite",
        )
        data = {name: [getattr(point, name) for point in self.points] for name in names}
        data["index"] = list(range(len(self.points)))
        if probes:
            for name, p in probes.items():
                if (
                    not isinstance(name, str)
                    or not name.strip()
                    or name in data
                    or not isinstance(p, (Probe, Peak))
                ):
                    raise ValueError(
                        "Use unique, nonempty response names and Probe or Peak objects."
                    )
                data[name] = []
                if isinstance(p, Peak):
                    for field_name in ("u", "theta", "side", "fiber", "member"):
                        key = f"{name}.{field_name}"
                        if key in probes:
                            raise ValueError(f"Peak location column {key!r} is already used.")
                        data[key] = []
            for point in self.points:
                values, locations = readings(probes, point.solution())
                for name, value in values.items():
                    data[name].append(value)
                for name, probe in locations.items():
                    for field_name in ("u", "theta", "side", "fiber", "member"):
                        data[f"{name}.{field_name}"].append(getattr(probe, field_name))
        return pl.DataFrame(data)


def _sparse_border(K, column, row, rhs):
    """Pivot the whole border if the structural block is singular at a fold."""
    diagonals = range(1 - len(K), len(K))
    A = diags([K[abs(i)] for i in diagonals], diagonals, shape=(len(column),) * 2, format="csc")
    matrix = bmat(
        [
            [A, csc_matrix(column[:, None])],
            [csc_matrix(row[None, :-1]), csc_matrix(row[-1:].reshape(1, 1))],
        ],
        format="csc",
    )
    # Natural ordering keeps the two dense borders last in an otherwise
    # narrow meridian matrix. Sparse LU can pivot the force equations.
    try:
        return splu(matrix, permc_spec="NATURAL").solve(rhs)
    except RuntimeError as exc:
        raise ConvergenceError(
            "Singular continuation equations. Check for a branch point."
        ) from exc


def _border(K, column, row, force, plane):
    """Solve the augmented equilibrium using one band factor and two right sides."""
    try:
        both, pd = solve(K, np.column_stack((force, column)))
        u, v = both.T
        denominator = row[-1] - row[:-1] @ v
        if denominator != 0 and np.all(np.isfinite(both)):
            rate = (plane - row[:-1] @ u) / denominator
            dq = u - rate * v
            # At a simple fold the two large particular solutions can
            # cancel. Switch to a pivoted border before losing accuracy.
            size = max(np.linalg.norm(u), abs(rate) * np.linalg.norm(v))
            if np.all(np.isfinite(dq)) and size <= 1e5 * max(
                np.linalg.norm(dq), np.finfo(float).tiny
            ):
                return np.r_[dq, rate], pd
    except np.linalg.LinAlgError:
        pass
    return _sparse_border(K, column, row, np.r_[force, plane]), positive(K)


class _Branch:
    def __init__(self, model, increment, preload, loads, preload_loads):
        from tensyl.shells.analysis.coupled import HarmonicModel

        self.model = model
        self.preload = preload
        self.increment = increment
        self.coupled = isinstance(model, HarmonicModel)
        self.base = model.base if self.coupled else model
        self.width = model.width if self.coupled else 1
        start = _combine(preload, increment, 0.0)
        end = _combine(preload, increment, 1.0)
        self.base._check_case(start)
        self.base._check_case(end)
        self.base._check_case(_combine(Case(name="zero", caps=start.caps), increment, 1.0))
        self.preload_loads = preload_loads
        if self.coupled:
            self.loads = tuple(model._ring(load)[2] for load in loads)
            self.dead = model._forces(start, preload_loads)
            applied = model._forces(end, loads)
            self.direction = applied - model._forces(start, ())
            self.layout = model._layout(end)
            self.band = self.layout.band
            if (increment.delta_temperature or preload.delta_temperature) and any(
                s.section.thermal is None for s in model.regions.values()
            ):
                raise ValueError("Thermal loading needs expansion data on every land.")
        else:
            self.layout = None
            self.band = model._band
            self.dead = np.zeros(self.band.size)
            self.direction = np.zeros(self.band.size)
            self.direction[0] = -increment.axial_force / (2 * np.pi)
            self.direction[-6] = -self.direction[0]
        if not (
            increment.pressure
            or increment.pressure_gradient
            or increment.delta_temperature
            or increment.extension
            or np.any(self.direction)
        ):
            raise ValueError("Supply a nonzero continuation increment.")
        self.scale = np.repeat(self.base._scale, self.width)
        self.force_scale = max(
            self.base._load_scale(start),
            self.base._load_scale(increment),
            np.max(abs(self.dead)),
            np.max(abs(self.direction)),
        )
        mesh = self.base._mesh
        # Parseval-weighted RMS of nodal translations. All slopes remain
        # in the equilibrium equations. No mesh-length factor weights them.
        w = np.zeros((mesh.size, self.width))
        w[mesh.translations] = np.r_[1.0, np.full(self.width - 1, 0.5)] / len(mesh.translations)
        self.weights = np.r_[w.ravel(), 1.0]
        if self.layout:
            for kept, removed, ratio in self.layout.ties:
                self.weights[kept] += ratio**2 * self.weights[removed]
        self.weights[self.band.fixed] = 0.0
        self.lift = np.zeros(self.band.size)
        self.lift[-6 * self.width] = increment.extension
        self.extra = self.lift[self.band.indices]
        self.extra_args = self.base._args(increment, 1.0)
        self.extra_args = (
            *self.extra_args[:3],
            np.zeros_like(self.extra_args[3]),
            *self.extra_args[4:],
        )

    def _system(self, x):
        factor = x[-1]
        case = _combine(self.preload, self.increment, float(factor))
        q = x[:-1].copy()
        if case.extension:
            q[-6 * self.width] = case.extension
        if self.coupled:
            F, K = self.model._assemble(
                q, case, 1.0, "nonlinear", self.layout, self.dead + factor * self.direction
            )
        else:
            F, K = self.model._assemble(q, case, 1.0, "nonlinear")
        if not np.all(np.isfinite(F)) or not np.all(np.isfinite(K)):
            raise ConvergenceError("Continuation reached a non-finite shell state.")
        return case, q, F, K

    def _column(self, q, K):
        """Derivative at fixed free displacement, including the prescribed end motion."""
        inc = self.increment
        rhs = -self.direction
        if inc.extension:
            rhs += self.band.scatter(np.einsum("eij,ej->ei", K, self.extra))
        if inc.pressure or inc.pressure_gradient or inc.delta_temperature:
            joints = self.base._mesh.joints
            coords = (self.layout.expand(q) if self.layout else q)[self.band.indices]
            if self.coupled:
                joint = (
                    joints.harmonic(coords, self.model._phi, self.model.space.project)
                    if joints
                    else None
                )
                f = self.model._projection.residual(
                    coords if joint is None else joint.local,
                    self.extra_args,
                    inc.delta_temperature,
                    loads_only=True,
                )
            else:
                joint = joints.axis(coords) if joints else None
                f = _kernel.residual(coords if joint is None else joint.local, *self.extra_args)
            if joint:
                f = joint.adjoint(f)
            extra = self.band.scatter(f)
            if self.layout:
                for kept, removed, ratio in self.layout.ties:
                    extra[kept] += ratio * extra[removed]
            rhs += extra
        rhs[self.band.fixed] = 0.0
        return rhs

    def solution(self, point):
        case, q, F, K = self._system(point._x)
        constrained = np.zeros_like(F)
        fixed = self.band.fixed
        constrained[fixed] = F[fixed]
        result = Equilibrium(
            point.iterations,
            point.residual,
            point.correction,
            point.positive_definite,
            constrained,
            q,
            self.band.assemble(K),
        )
        if self.coupled:
            loads = self.preload_loads + tuple(_scale(r, point.factor) for r in self.loads)
            return self.model._solution(case, result, "nonlinear", loads, self.layout)
        return self.model._solution(case, result, "nonlinear")

    def norm(self, x):
        return float(np.sqrt(self.weights @ x**2))

    def start(self, displacement_scale, tolerance, max_iterations):
        case = _combine(self.preload, self.increment, 0.0)
        kwargs = dict(tolerance=tolerance, max_iterations=max_iterations)
        if self.coupled:
            kwargs["loads"] = self.preload_loads
        initial = self.model.solve(case, **kwargs)
        x = np.r_[initial._q, 0.0]
        x[self.band.fixed] = 0.0
        _, q, _, K = self._system(x)
        rhs = self._column(q, K)
        try:
            raw = np.r_[solve(initial._tangent, -rhs)[0], 1.0]
        except np.linalg.LinAlgError as exc:
            raise ConvergenceError("Use a regular preload to start continuation.") from exc
        if displacement_scale is None:
            displacement_scale = max(
                float(np.sqrt(self.weights[:-1] @ raw[:-1] ** 2)),
                np.sqrt(np.finfo(float).eps) * self.base._length,
            )
        self.weights[:-1] /= displacement_scale**2
        tangent = raw / self.norm(raw)
        return PathPoint(
            0.0,
            float(tangent[-1]),
            0.0,
            initial.iterations,
            initial.residual,
            initial.correction,
            initial.positive_definite,
            _readonly(x),
            _readonly(tangent),
            self,
        ), displacement_scale

    def correct(self, origin, step, tolerance, max_iterations):
        predicted = origin._x + step * origin._t
        x = predicted.copy()
        row = self.weights * origin._t
        for i in range(1, max_iterations + 1):
            _, q, F, K = self._system(x)
            F[self.band.fixed] = 0.0
            residual = float(np.max(abs(F / self.scale)) / (self.force_scale or 1.0))
            column = self._column(q, K)
            band = self.band.assemble(K)
            delta, pd = _border(band, column, row, -F, float(row @ (predicted - x)))
            correction = max(
                abs(delta[-1]), float(np.max(abs(delta[:-1] * self.scale))) / self.base._length
            )
            if residual <= tolerance and correction <= tolerance and self.norm(delta) <= tolerance:
                tangent, _ = _border(band, column, row, np.zeros_like(F), 1.0)
                tangent /= self.norm(tangent)
                if not row @ tangent > 0.7:
                    raise ConvergenceError("Tangent turned too far for one predictor.")
                return PathPoint(
                    float(x[-1]),
                    float(tangent[-1]),
                    step,
                    i,
                    residual,
                    float(correction),
                    pd,
                    _readonly(x),
                    _readonly(tangent),
                    self,
                )
            x += delta
            if not self.norm(x - predicted) <= 0.5 * step:
                raise ConvergenceError("Correction exceeded half a predictor step.")
        raise ConvergenceError("Continuation correction did not converge.")

    def turn(self, left, right, tolerance, max_iterations):
        points = {0.0: left, right.step: right}

        def rate(step):
            if step not in points:
                points[step] = self.correct(left, step, tolerance, max_iterations)
            return points[step].load_rate

        location = brentq(rate, 0.0, right.step, xtol=max(1.0e-13, 0.1 * tolerance))
        if abs(points[location].load_rate) > max(1.0e-6, 10 * tolerance):
            raise ConvergenceError("Unable to resolve a simple turning point in this step.")
        return points[location]


def trace(
    model,
    increment: Case,
    *,
    preload: Case | None,
    loads: Iterable[RingAction],
    preload_loads: Iterable[RingAction],
    step: float,
    steps: int,
    min_step: float | None,
    displacement_scale: float | None,
    tolerance: float,
    max_iterations: int,
    stop_after_turns: int | None,
) -> EquilibriumPath:
    """Predict and correct an entire branch in a fixed displacement and load metric."""
    if preload is None:
        preload = Case(name="unloaded")
    if not isinstance(preload, Case) or not isinstance(increment, Case):
        raise ValueError("Supply the preload and increment as Case objects.")
    tolerance = controls(steps, max_iterations, tolerance)
    step = positive_number(step, name="step")
    minimum = step / 2048 if min_step is None else positive_number(min_step, name="min_step")
    if minimum > step:
        raise ValueError("min_step cannot exceed step.")
    if stop_after_turns is not None and (type(stop_after_turns) is not int or stop_after_turns < 1):
        raise ValueError("Choose a positive integer stop_after_turns.")
    if displacement_scale is not None:
        displacement_scale = positive_number(displacement_scale, name="displacement_scale")
    branch = _Branch(model, increment, preload, tuple(loads), tuple(preload_loads))
    start, scale = branch.start(displacement_scale, tolerance, max_iterations)
    points = [start]
    turns = []
    rejected = []
    ds = step
    status = "step_limit"
    while len(points) <= steps:
        last = points[-1]
        turn = None
        try:
            point = branch.correct(last, ds, tolerance, max_iterations)
            if last.load_rate * point.load_rate < 0 or point.load_rate == 0.0:
                turn = branch.turn(last, point, tolerance, max_iterations)
        except (ConvergenceError, np.linalg.LinAlgError) as exc:
            rejected.append((len(points) - 1, ds, str(exc)))
            if ds <= minimum:
                status = "step_too_small"
                break
            ds = max(minimum, ds * 0.5)
            continue
        points.append(point)
        if turn is not None:
            turns.append(turn)
            if len(turns) == stop_after_turns:
                status = "turn_limit"
                break
        if point.iterations <= 4:
            ds = min(ds * 1.35, step)
    return EquilibriumPath(
        preload,
        increment,
        scale,
        status,
        tuple(points),
        tuple(turns),
        tuple(rejected),
        tolerance,
        max_iterations,
    )
