"""Proportional linear bifurcation from a frozen state on the reference shell.

For comparison with Thornburgh and Hilburger, NASA/TM-2010-216876,
sections 2 and 6. See the handbook for the precise prestress convention.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import jax
import jax.numpy as jnp
import numpy as np
from scipy.sparse.linalg import LinearOperator, lobpcg

from tensyl.core._validation import positive_number
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.analysis.matrix_free import HarmonicShape, TrialSpace, extremal_vector
from tensyl.shells.drawing.loads import Case
from tensyl.shells.element import harmonics
from tensyl.shells.element.kernel import energy_density
from tensyl.shells.element.kinematics import measures
from tensyl.shells.element.mesh import Mesh
from tensyl.shells.results.evidence import Status
from tensyl.shells.system import action as tangent_action
from tensyl.shells.system.angular import Angular


@dataclass(frozen=True, slots=True, eq=False)
class LinearBuckling(HarmonicShape):
    """Largest reciprocal load from the frozen elastic stability pencil.

    The shape is relative. energy_fractions uses the unloaded uniform
    acreage metric, including when a land changes the elastic stiffness.
    residual is scaled by the larger action or a sampled operator scale.
    The equilibrium error concerns the linear prestress, before scaling.
    """

    orders: tuple[int, ...]
    angles: int
    increment: Case
    reciprocal: float
    sign_resolved: bool
    residual: float
    equilibrium_residual: float
    equilibrium_tolerance: float
    products: int
    energy_fractions: np.ndarray = field(repr=False)
    _amplitude: np.ndarray = field(repr=False)
    _mesh: Mesh = field(repr=False)
    _local: np.ndarray | None = field(repr=False)
    convergence: Convergence | None = None
    _space: Angular | None = field(default=None, repr=False)
    _unresolved_preload: bool = field(default=False, repr=False)

    @property
    def status(self) -> Status:
        if self.convergence and not self.convergence.resolved:
            return Status.UNRESOLVED_HARMONICS
        if self._unresolved_preload:
            return Status.UNRESOLVED_EQUILIBRIUM
        balance = self.equilibrium_residual
        if self.convergence and self._space and self._space.knots:
            balance = self.convergence.history[-1]["equilibria"][-1]["balance"]
        if balance > self.equilibrium_tolerance:
            return Status.UNRESOLVED_EQUILIBRIUM
        if not self.sign_resolved:
            return Status.UNRESOLVED_SIGN
        return Status.PREDICTED if self.reciprocal > 0.0 else Status.NO_POSITIVE_MULTIPLIER

    @property
    def factor(self) -> float | None:
        """Proportional factor if the linear field resolves the tested orders."""
        return 1.0 / self.reciprocal if self.status == "predicted" else None


def _resultants(q, shape, ref, abd, offset, phi):
    """S = ABD e'(0) q - S_thermal at the same physical quadrature points."""
    dofs = q.reshape(12, phi.shape[-1])
    value = jnp.einsum("qijv,vk->qijk", shape, dofs)
    field = harmonics.fields(value[:, None], phi, jnp)
    zero = jnp.zeros_like(field)

    def strains(y):
        return measures(y, ref[:, None, :], xp=jnp)[0]

    eta = jax.jvp(strains, (zero,), (field,))[1]
    return zero, eta @ abd.T - offset


_geometric = jax.vmap(
    jax.vmap(jax.hessian(energy_density), in_axes=(0, None, None, 0, None)),
    in_axes=(0, 0, None, 0, None),
)


def _initial(q, shape, ref, weights, abd, offset, p, phi):
    # The elastic term is already in K. Differentiate S.e - p V
    # with S held fixed, using the same curvature as the nonlinear model.
    zero, stress = _resultants(q, shape, ref[..., :-1] if p.ndim else ref, abd, offset, phi)
    H = _geometric(zero, ref, jnp.zeros_like(abd), -stress, p)
    return tangent_action._integrate(
        H.reshape(len(ref), phi.shape[-3], 18, 18), shape, weights, phi
    )


_initial_blocks = tangent_action._kernels(_initial)


def _direct(q, v, shape, ref, weights, abd, offset, p, phi):
    _, stress = _resultants(q, shape, ref[..., :-1] if p.ndim else ref, abd, offset, phi)
    return harmonics._product(
        jnp.zeros_like(q), v, shape, ref, weights, jnp.zeros_like(abd), -stress, p, phi
    )


_products = (
    jax.jit(jax.vmap(_direct, in_axes=(0, 0, 0, 0, 0, 0, 0, 0, None))),
    jax.jit(jax.vmap(_direct)),
)


class _Pencil(TrialSpace, LinearOperator):
    """Apply -G and K in unloaded acreage coordinates, including land corrections."""

    def __init__(self, state, orders, angles):
        super().__init__(state, orders, angles)
        LinearOperator.__init__(self, np.dtype(float), (self.metric.size,) * 2)
        self._action = tangent_action.prepare(
            self._projection,
            self.local,
            self.args,
            self._temperature,
            self._copies,
            _initial_blocks,
        )
        self._corrections = tangent_action.elastic_strips(
            self._projection,
            self.local,
            copies=self._copies,
            used=self._action.nbytes if self._action else 0,
        )

    def elastic(self, x):
        v = x.ravel()
        if not self._corrections:
            return v
        q = self.metric.expand(v)[self._indices].reshape(self.local.shape)
        f = tangent_action.elastic_action(self._corrections, q)
        return v + self.metric.adjoint(self._scatter(f))

    def _matvec(self, x):
        self.products += 1
        q = self.metric.expand(x.ravel())[self._indices].reshape(self.local.shape)
        if self._action:
            y = self._action.product(q)
        else:
            with jax.enable_x64():
                y = np.array(
                    _products[0](self.local, q, *self._projection.args(self.args), self.phi)
                )
                for strip in self._projection.strips:
                    args = strip.args(self._temperature)
                    s = strip.indices
                    y[s] += np.asarray(_products[args[-1].ndim == 5](self.local[s], q[s], *args))
        if self.joint:
            # At zero the first derivative of compatibility is the
            # identity. Nodal prestress also does work on its Hessian.
            y = self.joint.adjoint(y, base_force=self.raw, direction=q)
        return -self.metric.adjoint(self._scatter(y))


class _Elastic(LinearOperator):
    def __init__(self, pencil):
        self.pencil = pencil
        super().__init__(np.dtype(float), pencil.shape)

    def _matvec(self, x):
        return self.pencil.elastic(x)


def predict(state, orders, angles, tolerance, max_iterations, equilibrium_tolerance):
    """Solve -G v = mu K v. A positive largest mu gives the first positive factor."""
    if state.geometry != "linear":
        raise ValueError('Use geometry="linear" for a frozen prestress estimate.')
    tol = positive_number(tolerance, name="tolerance")
    limit = positive_number(equilibrium_tolerance, name="equilibrium_tolerance")
    if tol >= 1.0 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Choose tolerance below 1 and a positive integer iteration limit.")
    pencil = _Pencil(state, orders, angles)
    x = np.random.default_rng(1343).standard_normal(pencil.shape[0])
    x /= np.linalg.norm(x)
    # Power samples set an absolute residual scale and detect the
    # unloaded pencil before asking ARPACK for a starting vector.
    u = x
    for _ in range(4):
        y = pencil @ u
        scale = np.linalg.norm(y)
        if not scale > 0.0:
            raise ValueError("Supply a nonzero linear prestress.")
        u = y / scale
    if not pencil._corrections:
        # T^T K T = I, so only the geometric action is needed.
        v = extremal_vector(
            pencil, largest=True, scale=scale, start=x, tolerance=tol, max_iterations=max_iterations
        )
    else:
        # When the elastic stiffness varies around a ring, keep the
        # actual stiffness as the mass operator. LOBPCG needs no inverse.
        elastic = _Elastic(pencil)
        with warnings.catch_warnings():
            # Validate the final pair in relative units below, including
            # a best-iterate return at the internal iteration limit.
            warnings.filterwarnings("ignore", message="Exited .*", category=UserWarning)
            _, vectors = lobpcg(
                pencil,
                x[:, None],
                B=elastic,
                tol=scale * tol * 0.2,
                maxiter=max_iterations,
                largest=True,
            )
        v = vectors[:, 0]
    a = pencil @ v
    b = pencil.elastic(v)
    mu = float(np.dot(v, a) / np.dot(v, b))
    scale = max(np.linalg.norm(a), abs(mu) * np.linalg.norm(b), scale * np.linalg.norm(v))
    error = float(np.linalg.norm(a - mu * b))
    residual = float(error / scale)
    resolved = bool(abs(mu) * np.linalg.norm(b) > max(10 * error, 1e-12 * scale))
    if not np.isfinite(residual) or residual > tol:
        raise ArithmeticError(f"Linear buckling mode residual {residual:.3g} exceeds {tol:g}.")
    fractions, amplitude, local = pencil.mode(v)
    return LinearBuckling(
        pencil.orders,
        pencil.angles,
        state.case,
        mu,
        resolved,
        residual,
        pencil.equilibrium_residual,
        limit,
        pencil.products,
        fractions,
        amplitude,
        pencil._mesh,
        local,
        _space=pencil.space,
        _unresolved_preload=bool(
            getattr(state, "convergence", None) and not state.convergence.resolved
        ),
    )
