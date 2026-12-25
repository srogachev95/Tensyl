"""Updated equilibrium stability on an explicitly sampled proportional load path."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import ArrayLike
from scipy.linalg import eig_banded
from scipy.sparse import diags
from scipy.sparse.linalg import ArpackNoConvergence, eigsh

from tensyl.core._validation import positive_number
from tensyl.core.typing import FloatArray
from tensyl.core.validity import ValidityThresholds
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.analysis.loss import bisect
from tensyl.shells.drawing.loads import Case, ConvergenceError
from tensyl.shells.element._mesh import Mesh
from tensyl.shells.results.evidence import Status
from tensyl.shells.results.resolution import DEFAULT_THRESHOLDS, Resolution, mode_resolution
from tensyl.shells.system._band import multiply
from tensyl.shells.system._fourier import FourierTangent, orders_tuple
from tensyl.walls.state import _real

if TYPE_CHECKING:
    from tensyl.shells.analysis.critical import CriticalSensitivity
    from tensyl.shells.analysis.variable import Parameter
    from tensyl.shells.model import Model
    from tensyl.shells.solution import Solution


@dataclass(frozen=True, slots=True)
class StabilityCheck:
    """Definiteness of the constrained tangent in the listed Fourier spaces.

    A nonpositive order failed Cholesky. At a near-zero pivot, refine
    the load and check a negative direction before calling it unstable.
    """

    orders: tuple[int, ...]
    nonpositive: tuple[int, ...]

    @property
    def positive_definite(self) -> bool:
        """True only over the supplied orders at this equilibrium."""
        return not self.nonpositive


@dataclass(frozen=True, slots=True, eq=False)
class Mode:
    """A negative direction at an upper load, with unit peak nodal displacement.

    The residual is measured on the diagonally scaled tangent. shape stores
    complex axial, radial and positive-azimuth displacements at each node.
    The phase is arbitrary. A nearly repeated mode need not be unique.
    """

    order: int
    eigenvalue: float
    residual: float
    lower_work: float
    upper_work: float
    element_work: tuple[float, float] | None
    _amplitude: np.ndarray = field(repr=False)
    _mesh: Mesh = field(repr=False)
    _local: np.ndarray | None = field(repr=False)

    @property
    def shape(self) -> np.ndarray:
        shape = self._amplitude[self._mesh.translations]
        shape.setflags(write=False)
        return shape

    def resolution(
        self, *, thresholds: ValidityThresholds = DEFAULT_THRESHOLDS
    ) -> tuple[Resolution, ...]:
        """Measure both half waves against the drawing and mesh on each part."""
        return mode_resolution(
            self._mesh, (self.order,), self._amplitude[:, None], thresholds, local=self._local
        )

    def at(self, theta: ArrayLike) -> FloatArray:
        """Reconstruct physical displacement at angles in radians.

        Output axes are angle shape, meridional node, component. The
        arbitrary mode amplitude carries no displacement prediction.
        """
        phase = np.exp(1j * self.order * _real(theta, "theta"))
        return np.real(phase[..., None, None] * self.shape)


@dataclass(frozen=True, slots=True, eq=False)
class BucklingResult:
    """Sampled loss of definiteness, with explicit load and order coverage.

    The physical load is preload + factor * increment. A missing upper
    bound means all sampled points were positive definite. Several
    modes in a bracket remain competing candidates.
    """

    preload: Case
    increment: Case
    orders: tuple[int, ...]
    lower: float
    upper: float | None
    modes: tuple[Mode, ...]
    samples: tuple[tuple[float, tuple[int, ...]], ...] = field(repr=False)
    rejected: tuple[tuple[float, str], ...] = field(repr=False)
    lower_state: Solution = field(repr=False)
    upper_state: Solution | None = field(repr=False)
    tolerance: float
    solve_residuals: tuple[float, ...] = field(repr=False)

    unresolved_bracket: tuple[float, float] | None = None
    convergence: Convergence | None = None
    required_factor: float | None = None

    @property
    def bound(self):
        """Largest tested factor when the search found no loss."""
        return self.lower if self.status == "no_loss_sampled" else None

    @property
    def requirement(self):
        from tensyl.shells.analysis.capability import verdict

        if self.required_factor is None:
            return None
        if not self.convergence:
            return "unresolved"
        row = self.convergence.history[-1]
        return verdict(
            self.required_factor, row.get("bound"), row.get("bracket"), self.convergence.history
        )

    @property
    def max_residual(self) -> float:
        """Largest relative equilibrium residual among the accepted load samples."""
        return max(self.solve_residuals)

    def competitors(
        self,
        *,
        relative_gap: float,
        intervals: int = 4,
        rtol: float = 1.0e-5,
    ) -> tuple[BucklingResult, ...]:
        """Find additional order crossings near the first loss on this branch.

        Continue the same axisymmetric equilibrium through upper*(1+relative_gap).
        At each new crossing, remove its orders and test the remaining ones.
        Results contain additional brackets only. Orders tied at the first
        bracket are already in self.modes. Each order appears at most once.
        The equilibrium must stay regular in order zero. These are ideal
        competing modes on the primary path, never postbuckling predictions.
        """
        gap = positive_number(relative_gap, name="relative_gap")
        if self.upper is None or self.upper_state is None:
            raise ValueError("Bracket a first loss before searching for competitors.")
        if (
            0 not in self.orders
            or not self.upper_state.positive_definite
            or any(m.order == 0 for m in self.modes)
        ):
            raise ValueError("Include order zero and retain regular axisymmetric equilibrium.")
        stop = self.upper * (1.0 + gap)
        if not np.isfinite(stop) or stop <= self.upper:
            raise ValueError("Choose a resolvable finite relative_gap.")
        # All untouched orders were positive at the previous upper end.
        # Reuse its equilibrium and the original physical load coordinate.
        results = []
        previous = self
        while previous.upper is not None and previous.upper < stop:
            assert previous.upper_state is not None
            passed = {m.order for m in previous.modes}
            remaining = tuple(n for n in previous.orders if n not in passed)
            if not any(remaining):
                break
            trial = search(
                self.upper_state.model,
                self.increment,
                preload=self.preload,
                orders=remaining,
                max_factor=stop,
                intervals=intervals,
                rtol=rtol,
                tolerance=self.tolerance,
                start=(previous.upper, previous.upper_state),
            )
            if trial.upper is None:
                break
            results.append(trial)
            previous = trial
        return tuple(results)

    def linearize(
        self, *, wrt: Iterable[Parameter] | Parameter | None = None
    ) -> CriticalSensitivity:
        """Differentiate a single isolated nonzero-order crossing.

        Pass a DesignVariable for a smooth drawing change at fixed topology.

        Default to the available drawing dimensions. Prefix a load field
        with preload. or increment. to select its role on the path. Repeat
        the search on nearby designs to check order switches and resolution.
        """
        from tensyl.shells.analysis.critical import critical

        return critical(self, wrt=wrt)

    @property
    def factor(self) -> float | None:
        """Bracket midpoint, or None if no crossing was observed."""
        return (
            None
            if self.upper is None or self.status != "bracketed"
            else (self.lower + self.upper) / 2.0
        )

    @property
    def order(self) -> int | None:
        """Sole order at the upper end, or None for ties and incomplete crossings."""
        return self.modes[0].order if len(self.modes) == 1 else None

    @property
    def status(self) -> Status:
        """Report the search outcome separately from physical applicability."""
        if self.convergence and not self.convergence.resolved:
            return Status.UNRESOLVED_HARMONICS
        return Status.NO_LOSS_SAMPLED if self.upper is None else Status.BRACKETED


def _negative_vector(band):
    """Seek a negative direction near zero, with a full band fallback.

    The extremal band driver back-transforms a dense basis even when only
    one vector is requested. Near a refined crossing a few shift-invert
    vectors usually contain the negative direction we need. Independently
    verify its work on both bracketing tangents below.
    """
    if band.shape[1] > 240:
        offsets = range(1 - len(band), len(band))
        matrix = diags(
            [band[-i] if i <= 0 else band[i].conj() for i in offsets],
            offsets,
            shape=(band.shape[1],) * 2,
            format="csc",
        )
        try:
            start = np.random.default_rng(175).normal(size=band.shape[1])
            values, vectors = eigsh(matrix, k=3, sigma=0.0, which="LM", v0=start, tol=1.0e-11)
            i = int(np.argmin(values))
            if values[i] < 0.0:
                return values[i], vectors[:, i]
        except (ArpackNoConvergence, RuntimeError):
            # An exact zero can also make shift-invert singular.
            pass
    values, vectors = eig_banded(
        band, lower=True, select="i", select_range=(0, 0), check_finite=False
    )
    return values[0], vectors[:, 0]


class _UnresolvedWork(ArithmeticError):
    """A sample may lie too close to a zero of tangent work."""


def _mode(lower: FourierTangent, upper: FourierTangent, n: int) -> Mode:
    """Check a signed Rayleigh witness on both sides of the load bracket."""
    lo, hi = lower.band(n), upper.band(n)
    scale = 1 / np.sqrt(lo[0].real)
    scaled = hi.copy()
    for i in range(len(hi)):
        size = hi.shape[1] - i
        scaled[i, :size] *= scale[i:] * scale[:size]
    eigenvalue, vector = _negative_vector(scaled)
    # Bound the scaled tangent's spectral norm by its maximum row sum.
    rows = np.abs(scaled[0])
    for i in range(1, len(scaled)):
        rows[i:] += abs(scaled[i, :-i])
        rows[:-i] += abs(scaled[i, :-i])
    bound = float(np.max(rows))
    residual = float(np.linalg.norm(multiply(scaled, vector) - eigenvalue * vector)) / bound
    physical = scale * vector
    before = float(np.vdot(physical, multiply(lo, physical)).real)
    after = float(np.vdot(physical, multiply(hi, physical)).real)
    floor = 64 * np.finfo(float).eps * bound
    amplitude = upper.constraints(n).expand(physical)
    resolved = before > floor and after < -floor
    check = None
    if not resolved and before > 0.0 > after:
        # Localize the work scale. On highly graded meshes the largest
        # stiffness can come from elements where this mode hardly moves.
        from tensyl.shells.analysis._modal_gradient import element_work

        a, amag = element_work(lower.solution, n, amplitude)
        b, bmag = element_work(upper.solution, n, amplitude)
        threshold = 64 * np.finfo(float).eps
        resolved = (
            a > threshold * amag
            and b < -threshold * bmag
            and abs(before - a) < 0.05 * a
            and abs(after - b) < -0.05 * b
        )
        check = (a, b)
    if not residual <= 1.0e-8:
        raise ArithmeticError(f"Order {n} mode residual {residual:g} exceeds 1e-8.")
    if not resolved:
        raise _UnresolvedWork(
            f"Order {n} has no resolved sign change. Check conditioning and bracket width."
        )
    nodal = amplitude[upper.solution.model._mesh.translations]
    peak = np.unravel_index(np.argmax(abs(nodal)), nodal.shape)
    if abs(nodal[peak]) == 0.0:
        raise ArithmeticError(f"Order {n} has vanishing nodal translations. Refine the mesh.")
    shape = amplitude / nodal[peak]
    shape.setflags(write=False)
    mesh = upper.solution.model._mesh
    local = None
    if mesh.joints:
        joint = mesh.joints.axis(upper.solution._q[mesh.indices])
        local = joint.mode(shape[mesh.indices], n)[..., None]
    return Mode(n, float(eigenvalue), residual, before, after, check, shape, mesh, local)


def _combine(preload: Case, increment: Case, factor: float) -> Case:
    return Case(
        name=f"{increment.name} @ {factor:.12g}",
        pressure=preload.pressure + factor * increment.pressure,
        pressure_gradient=preload.pressure_gradient + factor * increment.pressure_gradient,
        axial_force=preload.axial_force + factor * increment.axial_force,
        extension=preload.extension + factor * increment.extension,
        delta_temperature=preload.delta_temperature + factor * increment.delta_temperature,
        caps=preload.caps or increment.caps,
    )


def _bracket(test, max_factor, intervals, rtol, *, start=0.0):
    """Advance monotonically until a signed loss, then bisect from the stable side."""
    limit = positive_number(max_factor, name="max_factor")
    tolerance = positive_number(rtol, name="rtol")
    if tolerance >= 1.0 or tolerance < 1.0e-10:
        raise ValueError("Choose 1e-10 <= rtol < 1 for a resolved factor bracket.")
    if isinstance(intervals, bool) or not isinstance(intervals, int) or intervals < 1:
        raise ValueError("intervals must be a positive integer.")
    rejected = []
    lo = start
    positive, failed = test(lo, None)
    if failed:
        raise ValueError("Preload already has a nonpositive tangent.")

    def advance(target):
        # A large trial can jump past a bifurcation into a region where
        # Newton stalls. Reduce that step without assigning it a sign.
        trial = target
        while True:
            try:
                tangent, bad = test(trial, positive.solution)
                return trial, tangent, bad
            except ConvergenceError as exc:
                rejected.append((trial, str(exc)))
                if trial - lo <= max(1.0e-12 * limit, tolerance * trial / 8):
                    raise ConvergenceError(
                        f"Cannot resolve equilibrium beyond factor {lo:g}. "
                        f"No instability inferred from the rejected step at {trial:g}. {exc}"
                    ) from exc
                trial = lo + (trial - lo) / 2

    for step in range(1, intervals + 1):
        target = limit if step == intervals else start + (limit - start) * (step / intervals)
        while lo < target:
            hi, negative, failed = advance(target)
            if failed:
                break
            lo, positive = hi, negative
        if failed:
            break
    else:
        return lo, None, positive, None, (), tuple(rejected)

    def midpoint(a, b):
        nonlocal positive, lo
        lo, positive, _ = a
        mid = lo + (b[0] - lo) / 2
        if mid in (lo, b[0]):
            raise ArithmeticError("Load bracket cannot be refined in double precision.")
        point = advance(mid)
        return point, point[2]

    (lo, positive, _), (hi, negative, failed) = bisect(
        (lo, positive, ()),
        (hi, negative, failed),
        midpoint,
        lambda a, b: b[0] - a[0] <= tolerance * b[0],
    )
    return lo, hi, positive, negative, failed, tuple(rejected)


def _recenter(test, lo, hi, positive, max_factor, rtol, *, start=0.0):
    """Leave a margin at each end without exceeding the requested bracket.

    A bisection midpoint can coincide with the root to working precision.
    Narrow the provisional interval, then put most of the tolerance into
    distance from that interval. Solve and test both new endpoints. No
    sign is inferred from the provisional samples.
    """
    for _ in range(3):
        mid = 0.5 * (lo + hi)
        tangent, bad = test(mid, positive.solution)
        if bad:
            hi = mid
        else:
            lo, positive = mid, tangent
    # The inner interval spans at most 1/8 of the original tolerance.
    # The new endpoints add at most 3/4 of the tolerance at the new load.
    margin = 0.375 * rtol * hi
    a = max(start, lo - margin)
    b = min(max_factor, hi + margin)
    left, earlier = test(a, positive.solution)
    right, failed = test(b, left.solution)
    if earlier or not failed or b - a > rtol * b:
        raise _UnresolvedWork("Could not center a signed stability bracket within rtol.")
    return a, b, left, right, tuple(_mode(left, right, n) for n in failed)


def search(
    model: Model,
    increment: Case,
    *,
    preload: Case | None,
    orders: Iterable[int],
    max_factor: float,
    intervals: int,
    rtol: float,
    tolerance: float,
    start: tuple[float, Solution] | None = None,
) -> BucklingResult:
    orders = orders_tuple(orders)
    if preload is None:
        preload = Case(name="unloaded")
    if not isinstance(increment, Case) or not isinstance(preload, Case):
        raise TypeError("Supply the increment and preload as Case objects.")
    if not any(
        (
            increment.pressure,
            increment.pressure_gradient,
            increment.axial_force,
            increment.extension,
            increment.delta_temperature,
        )
    ):
        raise ValueError("Specify a nonzero load increment.")
    origin = 0.0 if start is None else start[0]
    samples = []
    residuals = []

    def test(factor, initial):
        case = _combine(preload, increment, factor)
        solution = (
            start[1]
            if start is not None and factor == origin
            else model.solve(case, initial=initial, tolerance=tolerance)
        )
        if start is not None and not solution.positive_definite:
            raise ArithmeticError(
                f"Lost order-zero stability at factor {factor:g} while checking competitors."
            )
        residuals.append(solution.residual)
        tangent = FourierTangent(solution)
        failed = tangent.unstable(orders)
        samples.append((factor, failed))
        return tangent, failed

    lo, hi, positive, negative, failed, rejected = _bracket(
        test, max_factor, intervals, rtol, start=origin
    )
    if hi is None:
        return BucklingResult(
            preload,
            increment,
            orders,
            lo,
            None,
            (),
            tuple(samples),
            rejected,
            positive.solution,
            None,
            tolerance,
            tuple(residuals),
        )
    unresolved = None
    try:
        modes = tuple(_mode(positive, negative, n) for n in failed)
    except _UnresolvedWork:
        unresolved = (lo, hi)
        lo, hi, positive, negative, modes = _recenter(
            test, lo, hi, positive, max_factor, rtol, start=origin
        )
    return BucklingResult(
        preload,
        increment,
        orders,
        lo,
        hi,
        modes,
        tuple(samples),
        tuple(rejected),
        positive.solution,
        negative.solution,
        tolerance,
        tuple(residuals),
        unresolved,
    )
