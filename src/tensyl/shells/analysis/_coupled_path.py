"""Sample an updated coupled equilibrium path and check broader perturbations."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

import numpy as np

from tensyl.core._validation import positive_number
from tensyl.shells.analysis._matrix_free import CoupledStability, CoupledTangent
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.analysis.cyclic import CyclicTangent
from tensyl.shells.analysis.stability import _bracket, _combine
from tensyl.shells.drawing.loads import Case, RingAction, RingLoad
from tensyl.shells.results.evidence import Status
from tensyl.shells.system._fourier import orders_tuple

if TYPE_CHECKING:
    from tensyl.shells.solution import Solution


@dataclass(frozen=True, slots=True)
class StabilitySample:
    factor: float
    ratio: float
    residual: float
    equilibrium_residual: float
    dominant_order: int
    solve_residual: float
    family_ratios: tuple[tuple[int, float], ...]
    balance: float | None = None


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
    samples: tuple[StabilitySample, ...] = field(repr=False)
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
        """Maximum Newton residual on the retained equilibrium harmonics."""
        return max(sample.solve_residual for sample in self.samples)

    @property
    def status(self) -> Status:
        """Distinguish failed resolution, unsampled loss and a signed trial mode."""
        if self.convergence and not self.convergence.resolved:
            return Status.UNRESOLVED_HARMONICS
        if any(
            (s.equilibrium_residual if s.balance is None else s.balance)
            > self.equilibrium_tolerance
            for s in self.samples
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
    check: CoupledStability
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
    start = _combine(preload, increment, 0.0)
    model._forces(start, preload_loads)
    action = model._forces(_combine(preload, increment, 1.0), loads)
    if not (
        increment.pressure
        or increment.pressure_gradient
        or increment.axial_force
        or increment.extension
        or increment.delta_temperature
        or np.any(action - model._forces(_combine(preload, increment, 1.0), ()))
    ):
        raise ValueError("Specify a nonzero load increment.")
    rings = tuple(model._ring(load)[2] for load in loads)
    samples = []
    metric = None

    def test(factor, initial):
        nonlocal metric
        case = _combine(preload, increment, factor)
        actions = preload_loads + tuple(_scale(r, factor) for r in rings)
        solution = model.solve(
            case, loads=actions, initial=initial, tolerance=tolerance, solver=solver
        )
        balance = audit(factor, solution) if audit else None
        tangent = operator(solution, orders, angles, metric=metric)
        metric = tangent.metric
        check = tangent.minimum(tolerance=1.0e-8)
        samples.append(
            StabilitySample(
                factor,
                check.ratio,
                check.residual,
                check.equilibrium_residual,
                check.dominant_order,
                solution.residual,
                tangent.family_ratios,
                balance,
            )
        )
        return _Point(solution, check, tangent), check.ratio <= 0.0

    lo, hi, left, right, _, rejected = _bracket(test, max_factor, intervals, rtol)
    work = None
    if right is not None:
        work = left.tangent.work(right.check)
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
        left.check,
        right.check if right is not None else None,
        work,
        tuple(samples),
        rejected,
        equilibrium_tolerance,
        tolerance,
    )
