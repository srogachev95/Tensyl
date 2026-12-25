"""Block diagonalization of a real Fourier tangent by discrete rotational symmetry.

After a rotation of 2π/R, orders with n = ±k (mod R) transform in
the same real cyclic representation. Orthogonality of the roots of
unity eliminates cross-family work. See the derivation and the
unrestricted comparisons in the coupled shell guide.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from math import gcd
from types import MappingProxyType
from typing import TYPE_CHECKING

import jax
import jax.numpy as jnp
import numpy as np
from scipy.sparse.linalg import LinearOperator

from tensyl.shells.analysis.matrix_free import (
    CoupledStability,
    CoupledTangent,
    ModalCoordinates,
    minimum,
)
from tensyl.shells.element import harmonics
from tensyl.shells.element.kernel import energy_density
from tensyl.shells.solve.metric import Metric
from tensyl.shells.system import action as tangent_action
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


def _basis(orders, theta, repeats, k):
    """Phase quadrature for one nonzero residue pair on an arbitrary sector grid."""
    b = harmonics.basis(orders, theta)
    b[..., 0] = 0.0
    if 2 * k == repeats:
        # Alternating sign. Second variation has the same value on every sector.
        return np.expand_dims(b, axis=-4)
    signs = np.where(np.asarray(orders[1:]) % repeats == k, 1.0, -1.0)
    quadrature = np.zeros_like(b)
    quadrature[..., 1::2] = -signs * b[..., 2::2]
    quadrature[..., 2::2] = signs * b[..., 1::2]
    # Average of cos² or sin² over the R rotations is one half.
    return np.stack((b, quadrature), axis=-4) / np.sqrt(2.0)


def _directional(q, v, shape, ref, weights, abd, thermal, p, phi, basis):
    """Uncached second variation. Trial and equilibrium spaces have different sizes."""

    def physical(data, values):
        a = jnp.einsum("qijv,vw->qijw", shape, data.reshape(12, -1))
        return harmonics.fields(a[:, None], values, jnp)

    state = physical(q, phi)

    def energy(a):
        # basis has axes (meridian point, phase, angle, derivative, wave)
        # or just (phase, angle, derivative, wave) for a fixed arc.
        values = jnp.moveaxis(basis, 0, 1) if basis.ndim == 5 else basis[:, None]
        field = state + physical(a, values)
        density = energy_density(field, ref[:, None, :], abd, thermal, p)
        if weights.ndim == 2:
            return jnp.sum(weights * density)
        return jnp.dot(weights, jnp.mean(density, axis=-1).sum(axis=0))

    return jax.jvp(jax.grad(energy), (jnp.zeros_like(v),), (v,))[1]


_PRODUCTS = (
    jax.jit(jax.vmap(_directional, in_axes=(0, 0, 0, 0, 0, 0, 0, 0, None, None))),
    jax.jit(jax.vmap(_directional)),
)


@dataclass(slots=True)
class _Direct:
    local: np.ndarray
    args: tuple
    basis: np.ndarray

    def product(self, v):
        with jax.enable_x64():
            return np.asarray(
                _PRODUCTS[self.basis.ndim == 6](self.local, v, *self.args, self.basis)
            )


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
        self.space = (
            zero.space.extend(
                self.orders, zero.angles * repeats, 1, cutoff=zero.space.cutoff, phase=k
            )
            if zero.space.knots
            else None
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
            return (
                self.space.phases(a, repeats, k)
                if self.space
                else _basis(self.orders, a, repeats, k)
            )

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
    groups = {}
    for n in orders:
        k = min(n % repeats, (-n) % repeats)
        groups.setdefault(k, []).append(n)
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

    def minimum(self, *, tolerance, max_iterations=200):
        modes = {
            k: minimum(op, tolerance, max_iterations, self.zoned, family=True)
            for k, op in self.operators.items()
        }
        self.family_ratios = tuple((k, q.ratio) for k, q in modes.items())
        return min(modes.values(), key=lambda q: q.ratio)

    def work(self, witness):
        """Use the family of the upper witness even after an exchange of minima."""
        n = witness.dominant_order
        k = min(n % self.repeats, (-n) % self.repeats)
        operator = self.operators[k]
        if operator.orders != witness.orders:
            raise ValueError("Keep the same Fourier orders on both sides of the bracket.")
        v = witness._direction
        return float(v @ (operator @ v) / (v @ v))
