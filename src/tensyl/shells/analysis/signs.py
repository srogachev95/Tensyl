"""Resolve an eigenvector at the bracket or on request for a sample history."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

from tensyl.shells.analysis.cyclic import CyclicTangent
from tensyl.shells.analysis.matrix_free import CoupledStability, CoupledTangent

if TYPE_CHECKING:
    from tensyl.shells.solution import Solution


@dataclass(frozen=True, slots=True)
class Reading:
    ratio: float
    residual: float
    dominant_order: int | None
    families: tuple[tuple[int, float], ...]


class Sign:
    """A path point can retain its state without retaining any element tangents."""

    def __init__(self, state: Solution, op: CoupledTangent | CyclicTangent, orders, angles):
        self.equilibrium_residual = op.equilibrium_residual
        self._cyclic = isinstance(op, CyclicTangent)
        self._replay = (type(op), replace(state, _tangent=None), orders, angles, op.metric)
        self._reading: Reading | None = None
        positive = op.positive()
        self.fallback = None
        if positive is None:
            self.fallback = self.resolve(op)
            positive = self.fallback.ratio > 0
        self.failed = not positive

    def resolve(self, op, near=None) -> CoupledStability:
        if self.fallback is not None:
            return self.fallback
        check = op.minimum(tolerance=1e-8, near=near)
        self._reading = Reading(check.ratio, check.residual, check.dominant_order, op.family_ratios)
        self._replay = None
        return check

    @property
    def family_ratios(self) -> tuple[tuple[int, float], ...]:
        """A full-circle solve has no family comparisons to replay."""
        return self.reading.families if self._cyclic else ()

    @property
    def reading(self) -> Reading:
        if self._replay is not None:
            make, state, orders, angles, metric = self._replay
            self.resolve(make(state, orders, angles, metric=metric))
        assert self._reading is not None
        return self._reading
