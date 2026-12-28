"""Block diagonalization of a real Fourier tangent by discrete rotational symmetry.

After a rotation of 2π/R, orders with n = ±k (mod R) transform in
the same real cyclic representation. Orthogonality of the roots of
unity eliminates cross-family work. See the derivation and the
unrestricted comparisons in the coupled shell guide.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, replace
from math import gcd
from types import MappingProxyType
from typing import TYPE_CHECKING

import numpy as np
from scipy.sparse.linalg import LinearOperator

from tensyl.shells.analysis.matrix_free import (
    CoupledStability,
    CoupledTangent,
    ModalCoordinates,
    minimum,
    positive,
)
from tensyl.shells.element import harmonics
from tensyl.shells.solve.metric import Metric
from tensyl.shells.system import action as tangent_action
from tensyl.shells.system import families
from tensyl.shells.system.fourier import orders_tuple, restriction

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.drawing.loads import Case


@dataclass(frozen=True, slots=True)
class CyclicStability:
    """Lowest tangent work in each requested family of sector phase shifts.

    repeats is the equilibrium symmetry. angles is the quadrature count
    in one equilibrium sector. Each mode retains only its family plus
    the constant column required for real Fourier reconstruction.
    """

    case: Case
    orders: tuple[int, ...]
    repeats: int
    angles: int
    modes: Mapping[int, CoupledStability]

    @property
    def family(self) -> int:
        """Sector phase index of the lowest computed work ratio."""
        return min(self.modes, key=lambda k: self.modes[k].ratio)

    @property
    def governing(self) -> CoupledStability:
        """The mode with the lowest work ratio in the supplied space."""
        return self.modes[self.family]

    @property
    def equilibrium_residual(self) -> float:
        """Wider equilibrium error in the sector-periodic family."""
        return self.modes[0].equilibrium_residual

    def table(self) -> pl.DataFrame:
        """One lowest mode per real cyclic family. phase is in radians."""
        import polars as pl

        return pl.DataFrame(
            [
                dict(
                    family=k,
                    phase=2 * np.pi * k / self.repeats,
                    orders=list(mode.orders[1:] if k else mode.orders),
                    dominant_order=mode.dominant_order,
                    ratio=mode.ratio,
                    residual=mode.residual,
                    equilibrium_residual=mode.equilibrium_residual,
                    products=mode.products,
                    governing=k == self.family,
                )
                for k, mode in self.modes.items()
            ]
        )


@dataclass(slots=True)
class _Direct:
    local: np.ndarray
    args: tuple
    basis: np.ndarray

    def product(self, v):
        return tangent_action.phase_product(self.local, v, self.args, self.basis)


def _term(local, args, basis, cached):
    if cached is None:
        return _Direct(local, args, basis)
    if basis.ndim == 6:
        basis = basis.swapaxes(1, 2).reshape(len(local), basis.shape[2], -1, *basis.shape[-2:])
    return tangent_action.Term(cached.H, basis)


class _Block(ModalCoordinates, LinearOperator):
    """One nonperiodic real family using only the sector's physical Hessians."""

    def __init__(self, state, zero, orders, k, metric):
        base = state.model.base
        self.orders = (0, *orders)
        repeats = state.model.repeats
        if metric is not None and state.case.axial_force and 1 in orders:
            restriction(base, state.case, 1)
        self._zero = zero
        self.space = zero.space.extend(
            self.orders, zero.angles * repeats, 1, cutoff=zero.space.cutoff, phase=k
        )
        self.metric = (
            Metric(base, state.case, self.orders, omit_constant=True, space=self.space)
            if metric is None
            else metric
        )
        self._mesh = base._mesh
        self._indices = self._mesh.indices
        self.angles = zero.angles * repeats // gcd(repeats, k)
        self.equilibrium_residual = zero.equilibrium_residual
        self.products = 0
        theta = zero.space.theta

        def projected(a):
            return self.space.phases(a, repeats, k)

        basis = projected(theta)
        self.joint = None
        self.weights = None
        if zero.joint:
            self.joint, self.weights = zero.joint.family(basis, zero.raw, zero.space.weights)
        cache = zero._action
        self.main = _term(
            zero.local,
            (*zero._projection.args(zero.args), zero.phi),
            basis,
            cache.main if cache else None,
        )
        self.strips = []
        for i, strip in enumerate(zero._projection.strips):
            span = strip.indices
            terms = _term(
                zero.local[span],
                strip.args(zero._temperature),
                projected(strip.theta),
                cache.strips[i][1] if cache else None,
            )
            self.strips.append((span, terms))
        super().__init__(np.dtype(float), (self.metric.size,) * 2)

    def bands(self, *, current_only=False):
        return self._zero.bands(space=self.space, current_only=current_only)

    def _matvec(self, x):
        self.products += 1
        q = self.metric.expand(x.ravel())
        raw = q[self._indices].reshape(len(self._indices), -1)
        v = self.joint.direct(raw) if self.joint else raw
        force = self.main.product(v)
        if self.strips:
            force = force.copy()
            for span, term in self.strips:
                force[span] += term.product(v[span])
        if self.joint:
            force = self.joint.adjoint(force, base_weights=self.weights, direction=raw)
        return self.metric.adjoint(self._scatter(force))


def blocks(state, orders, angles, *, metrics=None):
    """Generate each real block once. Reuse the periodic base and element tangents."""
    repeats = state.model.repeats
    if repeats < 2:
        raise ValueError("Use stability() for an equilibrium without rotational repetition.")
    orders = tuple(sorted(orders_tuple(orders)))
    harmonics.columns(state.model.orders, orders)
    groups = families.split(orders, repeats)
    if state.model.space.knots:
        # Translated edges still span phases that have no ordinary
        # wave in a sparse request. Keep the requested period.
        repeat = gcd(*orders) or 1
        for k in range(1, repeats // repeat // 2 + 1):
            groups.setdefault(k * repeat, ())
    required = max(state.model.angles, 2 * (orders[-1] + state.model.orders[-1]) // repeats + 1)
    if angles is None:
        angles = required
    if type(angles) is not int or angles < required:
        raise ValueError(f"Use at least {required} angles per equilibrium sector.")
    if metrics is None:
        metrics = {}
    zero = CoupledTangent(state, groups.pop(0), angles, cutoff=orders[-1], metric=metrics.get(0))
    zero.prepare()
    yield 0, zero
    for k in sorted(groups):
        yield k, _Block(state, zero, groups[k], k, metrics.get(k))


def cyclic_stability(state, orders, angles, tolerance, max_iterations):
    orders = tuple(sorted(orders_tuple(orders)))
    modes = {
        k: minimum(op, tolerance, max_iterations, bool(state.model.regions), family=True)
        for k, op in blocks(state, orders, angles)
    }
    return CyclicStability(
        state.case, orders, state.model.repeats, modes[0].angles, MappingProxyType(modes)
    )


class CyclicTangent:
    """All phase families for a load-path sample, sharing periodic element work."""

    def __init__(self, state, orders, angles=None, *, metric=None):
        self.repeats = state.model.repeats
        self.operators = dict(blocks(state, orders, angles, metrics=metric))
        self.metric = {k: op.metric for k, op in self.operators.items()}
        self.zoned = bool(state.model.regions)
        self.family_ratios = ()
        self.equilibrium_residual = self.operators[0].equilibrium_residual

    def positive(self) -> bool | None:
        """Test every family without retaining its bands or recovering a mode."""
        signs = [positive(op) for op in self.operators.values()]
        return None if None in signs else all(signs)

    def minimum(self, *, tolerance, max_iterations=200, near=None):
        modes = {
            k: minimum(op, tolerance, max_iterations, self.zoned, family=True, near=near)
            for k, op in self.operators.items()
        }
        self.family_ratios = tuple((k, q.ratio) for k, q in modes.items())
        winner = min(modes.values(), key=lambda q: q.ratio)
        # A lower bound for the whole trial space needs one for
        # every family, including any that required iteration.
        bounds = [q.bound for q in modes.values() if q.bound is not None]
        bound = min(bounds) if len(bounds) == len(modes) else None
        return replace(winner, bound=bound)

    def work(self, witness):
        """Use the family of the upper witness even after an exchange of minima."""
        k = witness._space.phase
        operator = self.operators[k]
        if operator.orders != witness.orders:
            raise ValueError("Keep the same Fourier orders on both sides of the bracket.")
        v = witness._direction
        return float(v @ (operator @ v) / (v @ v))
