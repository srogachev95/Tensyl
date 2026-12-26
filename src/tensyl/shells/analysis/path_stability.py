"""First sampled loss along an ordered path, including a turning point."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from tensyl.core._validation import positive_number
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.analysis.cyclic import CyclicTangent
from tensyl.shells.analysis.loss import bisect
from tensyl.shells.analysis.matrix_free import CoupledStability, CoupledTangent
from tensyl.shells.analysis.signs import Sign
from tensyl.shells.analysis.stability import Mode, _mode
from tensyl.shells.results.evidence import Status
from tensyl.shells.system.fourier import FourierTangent, orders_tuple

if TYPE_CHECKING:
    from tensyl.shells.analysis.continuation import EquilibriumPath, PathPoint


@dataclass(frozen=True, slots=True)
class PathSample:
    """Conditions at one stability trial, in evaluation order."""

    distance: float
    factor: float
    residual: float
    equilibrium_residual: float
    nonpositive: tuple[int, ...] | None
    ratio: float | None
    family_ratios: tuple[tuple[int, float], ...] = ()
    balance: float | None = None

    @property
    def failed(self):
        return bool(self.nonpositive) if self.ratio is None else self.ratio <= 0.0


@dataclass(frozen=True, slots=True)
class _Sample:
    distance: float
    factor: float
    residual: float
    equilibrium_residual: float
    nonpositive: tuple[int, ...] | None
    sign: Sign | None
    balance: float | None = None

    @property
    def failed(self):
        return self.sign.failed if self.sign else bool(self.nonpositive)

    def detail(self):
        mode = self.sign.reading if self.sign else None
        return PathSample(
            self.distance,
            self.factor,
            self.residual,
            self.equilibrium_residual,
            self.nonpositive,
            mode.ratio if mode else None,
            mode.families if mode else (),
            self.balance,
        )


@dataclass(frozen=True, slots=True, eq=False)
class PathBuckling:
    """Two successive points in path order. Load itself can reverse inside the bracket."""

    orders: tuple[int, ...]
    before: PathPoint = field(repr=False)
    after: PathPoint | None = field(repr=False)
    turn: PathPoint | None
    modes: tuple[Mode | CoupledStability, ...] = field(repr=False)
    work: tuple[tuple[float, float], ...]
    _history: tuple[_Sample, ...] = field(repr=False)
    equilibrium_tolerance: float
    path_status: Status
    convergence: Convergence | None = None

    @property
    def sample_count(self) -> int:
        return len(self._history)

    @property
    def samples(self) -> tuple[PathSample, ...]:
        """Resolve intermediate modal readings only when the history is requested."""
        return tuple(s.detail() for s in self._history)

    @property
    def increment(self):
        return self.before._branch.increment

    @property
    def preload(self):
        return self.before._branch.preload

    @property
    def status(self) -> Status:
        if self.convergence and not self.convergence.resolved:
            return Status.UNRESOLVED_HARMONICS
        if any(
            (p.equilibrium_residual if p.balance is None else p.balance)
            > self.equilibrium_tolerance
            for p in self._history
        ):
            return Status.UNRESOLVED_EQUILIBRIUM
        if self.after is None:
            return (
                Status.INCOMPLETE_PATH
                if self.path_status == Status.STEP_TOO_SMALL
                else Status.NO_LOSS_SAMPLED
            )
        if not self.work or any(not (a > 0.0 > b) for a, b in self.work):
            return Status.UNRESOLVED_MODE
        return Status.BRACKETED

    @property
    def factor(self) -> float | None:
        """Multiplier at a bracketed turn or midpoint of the two sampled multipliers."""
        if self.after is None or self.status != "bracketed":
            return None
        if self.turn is not None:
            return self.turn.factor
        return 0.5 * (self.before.factor + self.after.factor)

    @property
    def order(self) -> int | None:
        """Unique Fourier order or the dominant order of a coupled mode."""
        if len(self.modes) != 1:
            return None
        mode = self.modes[0]
        return mode.order if isinstance(mode, Mode) else mode.dominant_order


@dataclass(slots=True)
class _Trial:
    point: PathPoint
    sample: _Sample
    operator: FourierTangent | CoupledTangent | CyclicTangent


def _controls(orders, cyclic, rtol, equilibrium_tolerance):
    if type(cyclic) is not bool:
        raise TypeError("Use True or False for cyclic.")
    operator = CyclicTangent if cyclic else CoupledTangent
    selected = tuple(sorted(orders_tuple(orders)))
    if selected[0] != 0:
        raise ValueError("Include order zero to test the traced equilibrium branch.")
    tol = positive_number(rtol, name="rtol")
    if not 1.0e-10 <= tol < 1.0:
        raise ValueError("Choose 1e-10 <= rtol < 1.")
    limit = positive_number(equilibrium_tolerance, name="equilibrium_tolerance")
    return operator, selected, tol, limit


def first_loss(
    path: EquilibriumPath, orders, angles, rtol, equilibrium_tolerance, cyclic, *, audit=None
):
    operator, selected, tol, limit = _controls(orders, cyclic, rtol, equilibrium_tolerance)
    samples = []
    metric = None

    def evaluate(point, distance):
        nonlocal metric
        state = point.solution()
        balance = audit(point.factor, state) if audit else None
        if not state.model.coupled:
            if cyclic:
                raise ValueError("Cyclic families need a repeated Fourier equilibrium.")
            if angles is not None:
                raise ValueError("Select angles only for a coupled Fourier equilibrium.")
            op = FourierTangent(state)
            sample = _Sample(
                distance, point.factor, point.residual, point.residual, op.unstable(selected), None
            )
        else:
            op = operator(state, selected, angles, metric=metric)
            metric = op.metric
            sign = Sign(state, op, selected, angles)
            sample = _Sample(
                distance,
                point.factor,
                point.residual,
                sign.equilibrium_residual,
                None,
                sign,
                balance,
            )
        samples.append(sample)
        return _Trial(point, sample, op)

    left = evaluate(path.points[0], 0.0)
    if left.sample.failed:
        raise ValueError("Preload already has a nonpositive tangent.")
    distance = 0.0
    for point in path.points[1:]:
        right = evaluate(point, distance + point.step)
        if right.sample.failed:
            break
        left = right
        distance += point.step
    else:
        return PathBuckling(
            selected, left.point, None, None, (), (), tuple(samples), limit, path.status
        )

    # All refinements use the same tangent hyperplane chart, including
    # at a fold where the load alone is multivalued as a path coordinate.
    origin = left.point
    end = right.point
    branch = origin._branch

    def midpoint(low, high):
        a, b = low[0], high[0]
        mid = a + 0.5 * (b - a)
        if not a < mid < b:
            raise ArithmeticError("Cannot refine the stability interval at this precision.")
        p = branch.correct(origin, mid, path.tolerance, path.max_iterations)
        check = evaluate(p, distance + mid)
        return (mid, check), check.sample.failed

    def resolved(low, high):
        scale = max(abs(low[1].point.factor), abs(high[1].point.factor), 1e-10)
        return high[0] - low[0] <= tol * scale

    (_, left), (_, right) = bisect((0.0, left), (end.step, right), midpoint, resolved)
    turn = None
    if left.point.load_rate * right.point.load_rate <= 0.0:
        turn = branch.turn(origin, end, path.tolerance, path.max_iterations)
    if right.sample.sign is None:
        assert isinstance(left.operator, FourierTangent) and isinstance(
            right.operator, FourierTangent
        )
        modes = tuple(
            _mode(left.operator, right.operator, n) for n in right.sample.nonpositive or ()
        )
        work = tuple((mode.lower_work, mode.upper_work) for mode in modes)
    else:
        assert isinstance(left.operator, (CoupledTangent, CyclicTangent))
        check = right.sample.sign.resolve(right.operator)
        work = ((left.operator.work(check), check.ratio),)
        modes = (check,)
    return PathBuckling(
        selected, left.point, right.point, turn, modes, work, tuple(samples), limit, path.status
    )
