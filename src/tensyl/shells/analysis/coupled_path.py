"""Sample an updated coupled equilibrium path and check broader perturbations."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

import numpy as np

from tensyl.core._validation import positive_number
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.analysis.capability import verdict
from tensyl.shells.analysis.cyclic import CyclicTangent
from tensyl.shells.analysis.loss import bracket, combine
from tensyl.shells.analysis.matrix_free import CoupledStability, CoupledTangent
from tensyl.shells.analysis.signs import Sign
from tensyl.shells.drawing.loads import Case, RingAction, RingLoad
from tensyl.shells.results.evidence import Status
from tensyl.shells.system.fourier import orders_tuple

if TYPE_CHECKING:
    from tensyl.shells.solution import Solution


@dataclass(frozen=True, slots=True)
class StabilitySample:
    factor: float
    ratio: float
    residual: float
    equilibrium_residual: float
    dominant_order: int | None
    solve_residual: float
    family_ratios: tuple[tuple[int, float], ...]
    balance: float | None = None


@dataclass(frozen=True, slots=True)
class _Sample:
    factor: float
    solve_residual: float
    balance: float | None
    sign: Sign

    def detail(self) -> StabilitySample:
        mode = self.sign.reading
        return StabilitySample(
            self.factor,
            mode.ratio,
            mode.residual,
            self.sign.equilibrium_residual,
            mode.dominant_order,
            self.solve_residual,
            mode.families,
            self.balance,
        )


@dataclass(frozen=True, slots=True, eq=False)
class CoupledBuckling:
    """Sampled bracket on one nonlinear solution branch.

    Inspect the equilibrium error, tested order range and sampling before
    using any factor. A positive Ritz value does not certify a lower bound.
    """

    orders: tuple[int, ...]
    preload: Case
    increment: Case
    preload_loads: tuple[RingAction, ...]
    loads: tuple[RingAction, ...]
    lower: float
    upper: float | None
    lower_state: Solution = field(repr=False)
    upper_state: Solution | None = field(repr=False)
    lower_check: CoupledStability = field(repr=False)
    upper_check: CoupledStability | None = field(repr=False)
    lower_work: float | None
    _history: tuple[_Sample, ...] = field(repr=False)
    rejected: tuple[tuple[float, str], ...] = field(repr=False)
    equilibrium_tolerance: float
    tolerance: float
    convergence: Convergence | None = None
    required_factor: float | None = None

    @property
    def bound(self):
        """Largest tested factor when the search found no loss."""
        return self.lower if self.status == "no_loss_sampled" else None

    @property
    def requirement(self):
        if self.required_factor is None:
            return None
        if not self.convergence:
            return "unresolved"
        row = self.convergence.history[-1]
        return verdict(
            self.required_factor, row.get("bound"), row.get("bracket"), self.convergence.history
        )

    @property
    def sample_count(self) -> int:
        return len(self._history)

    @property
    def family_history(self):
        """Keep the sampled factors even when no sector comparisons were requested."""
        return tuple((s.factor, s.sign.family_ratios) for s in self._history)

    @property
    def samples(self) -> tuple[StabilitySample, ...]:
        """Resolve intermediate modal readings only when the history is requested."""
        return tuple(s.detail() for s in self._history)

    @property
    def max_residual(self) -> float:
        """Maximum Newton residual on the retained equilibrium harmonics."""
        return max(sample.solve_residual for sample in self._history)

    @property
    def status(self) -> Status:
        """Distinguish failed resolution, unsampled loss and a signed trial mode."""
        if self.convergence and not self.convergence.resolved:
            return Status.UNRESOLVED_HARMONICS
        if any(
            (s.sign.equilibrium_residual if s.balance is None else s.balance)
            > self.equilibrium_tolerance
            for s in self._history
        ):
            return Status.UNRESOLVED_EQUILIBRIUM
        if self.upper_check is None:
            return Status.NO_LOSS_SAMPLED
        if self.lower_work is None or not self.lower_work > 0.0 > self.upper_check.ratio:
            return Status.UNRESOLVED_MODE
        return Status.BRACKETED

    @property
    def factor(self) -> float | None:
        if self.upper is None or self.status != "bracketed":
            return None
        return (self.lower + self.upper) / 2.0


@dataclass(frozen=True, slots=True)
class _Point:
    solution: Solution
    sign: Sign
    tangent: CoupledTangent | CyclicTangent


def _scale(load: RingLoad, factor: float):
    return replace(
        load,
        cosine=tuple(factor * x for x in load.cosine),
        sine=tuple(factor * x for x in load.sine),
    )


def scan(
    model,
    increment,
    *,
    orders,
    loads,
    preload,
    preload_loads,
    angles,
    max_factor,
    intervals,
    rtol,
    tolerance,
    equilibrium_tolerance,
    solver,
    cyclic,
    audit=None,
):
    preload = Case(name="unloaded") if preload is None else preload
    if not isinstance(preload, Case) or not isinstance(increment, Case):
        raise TypeError("Supply the increment and preload as Case objects.")
    equilibrium_tolerance = positive_number(equilibrium_tolerance, name="equilibrium_tolerance")
    if type(cyclic) is not bool:
        raise TypeError("Use True or False for cyclic.")
    operator = CyclicTangent if cyclic else CoupledTangent
    orders = tuple(sorted(orders_tuple(orders)))
    preload_loads = tuple(preload_loads)
    loads = tuple(loads)
    start = combine(preload, increment, 0.0)
    model._forces(start, preload_loads)
    action = model._forces(combine(preload, increment, 1.0), loads)
    if not (
        increment.pressure
        or increment.pressure_gradient
        or increment.axial_force
        or increment.extension
        or increment.delta_temperature
        or np.any(action - model._forces(combine(preload, increment, 1.0), ()))
    ):
        raise ValueError("Specify a nonzero load increment.")
    rings = tuple(model._ring(load)[2] for load in loads)
    samples = []
    metric = None

    def test(factor, initial):
        nonlocal metric
        case = combine(preload, increment, factor)
        actions = preload_loads + tuple(_scale(r, factor) for r in rings)
        solution = model.solve(
            case, loads=actions, initial=initial, tolerance=tolerance, solver=solver
        )
        balance = audit(factor, solution) if audit else None
        tangent = operator(solution, orders, angles, metric=metric)
        metric = tangent.metric
        sign = Sign(solution, tangent, orders, angles)
        samples.append(_Sample(factor, solution.residual, balance, sign))
        return _Point(solution, sign, tangent), sign.failed

    lo, hi, left, right, _, rejected = bracket(test, max_factor, intervals, rtol)
    lower = left.sign.resolve(left.tangent)
    upper = None
    work = None
    if right is not None:
        upper = right.sign.resolve(right.tangent, near=lower)
        work = left.tangent.work(upper)
    return CoupledBuckling(
        orders,
        preload,
        increment,
        preload_loads,
        loads,
        lo,
        hi,
        left.solution,
        right.solution if right is not None else None,
        lower,
        upper,
        work,
        tuple(samples),
        rejected,
        equilibrium_tolerance,
        tolerance,
    )
