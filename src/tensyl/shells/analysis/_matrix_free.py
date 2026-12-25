"""Matrix-free curvature of the total potential about a bent equilibrium."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import gcd
from typing import TYPE_CHECKING

import numpy as np
from scipy.linalg import cholesky_banded, get_blas_funcs
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

from tensyl.core.validity import ValidityThresholds
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.element import _harmonics
from tensyl.shells.element._mesh import Mesh
from tensyl.shells.results.resolution import DEFAULT_THRESHOLDS, Resolution, mode_resolution
from tensyl.shells.system import _action
from tensyl.shells.system._angular import Angular
from tensyl.shells.system._band import Band
from tensyl.shells.system._fourier import evaluate, orders_tuple, polynomial, restriction
from tensyl.shells.system._projection import Projection
from tensyl.walls.state import _readonly, _real

dtbsv = get_blas_funcs("tbsv", dtype=np.float64)
ztbsv = get_blas_funcs("tbsv", dtype=np.complex128)

if TYPE_CHECKING:
    from tensyl.shells.analysis.coupled import HarmonicSolution
    from tensyl.shells.element._joint import HarmonicMap
    from tensyl.shells.results.solution import Solution


def pair_peak(array, core):
    """Peak over constant, each physical phase pair and the orthogonal complement."""
    return float(
        max(
            np.max(abs(array[:, 0])),
            np.max(
                np.linalg.norm(array[:, 1:core].reshape(len(array), -1, 2), axis=-1), initial=0.0
            ),
            np.max(np.linalg.norm(array[:, core:], axis=1), initial=0.0),
        )
    )


class HarmonicShape:
    """Physical translations and directional scales for a real Fourier mode."""

    __slots__ = ()
    if TYPE_CHECKING:
        orders: tuple[int, ...]
        _amplitude: np.ndarray
        energy_fractions: np.ndarray
        _mesh: Mesh
        _space: Angular | None
        _local: np.ndarray | None

    @property
    def coefficients(self) -> np.ndarray:
        """Relative translations [node, component, harmonic] with columns 0, cos, sin, ..."""
        nodal = self._amplitude[self._mesh.translations]
        nodal.setflags(write=False)
        return nodal

    @property
    def edge_fraction(self):
        """Share of reference energy outside the ordinary Fourier waves."""
        return max(0.0, 1.0 - float(sum(self.energy_fractions)))

    @property
    def dominant_order(self) -> int:
        """Order carrying most of the reference elastic energy of the mode."""
        return self.orders[int(np.argmax(self.energy_fractions))]

    def resolution(
        self, *, thresholds: ValidityThresholds = DEFAULT_THRESHOLDS
    ) -> tuple[Resolution, ...]:
        """Measure the combined shape including both phases of every trial order."""
        q = self._amplitude
        complex_q = np.column_stack((q[:, 0], q[:, 1::2] - 1j * q[:, 2::2]))
        return mode_resolution(
            self._mesh, self.orders, complex_q, thresholds, local=self._local, space=self._space
        )

    def at(self, theta):
        """Relative nodal perturbation in axial, radial, positive azimuthal order."""
        basis = (
            self._space.at(_real(theta, "theta"))
            if self._space
            else _harmonics.basis(self.orders, _real(theta, "theta"))
        )
        nodal = self.coefficients
        return np.einsum("...k,ijk->...ij", basis[..., 0, :], nodal)


@dataclass(frozen=True, slots=True, eq=False)
class CoupledStability(HarmonicShape):
    """Lowest computed ratio of current to unstressed elastic tangent work.

    A negative ratio witnesses instability. Positive Ritz values are
    estimates in the tested space. Check the residual on that wider
    space before treating the input as an equilibrium.
    """

    orders: tuple[int, ...]
    angles: int
    ratio: float
    residual: float
    equilibrium_residual: float
    products: int
    energy_fractions: np.ndarray = field(repr=False)
    _amplitude: np.ndarray = field(repr=False)
    _mesh: Mesh = field(repr=False)
    _direction: np.ndarray = field(repr=False)
    _local: np.ndarray | None = field(repr=False)
    convergence: Convergence | None = None
    _space: Angular | None = field(default=None, repr=False)


class _Metric:
    """Per-order Cholesky map T such that Tᵀ K(reference) T = I.

    The physical field uses real coefficients (cos, sin) while each
    12-wide elastic band acts on the complex coefficient cos - i sin.
    Nonconstant waves have mean square one half.
    """

    def __init__(self, base, case, orders, *, omit_constant=False, space=None):
        m = base._mesh
        coefficients = polynomial(base, np.zeros(m.size), case, 0.0)
        self.core = 2 * len(orders) - 1
        self.columns = self.core if space is None else space.width
        self.raw = (m.size, self.columns)
        self.blocks = []
        free = np.ones(self.raw, dtype=bool)
        for j, n in enumerate(orders):
            conditions = restriction(base, case, n)
            band = evaluate(coefficients, n, conditions)
            L = cholesky_banded(band, lower=True, check_finite=True)
            c = 2 * j - 1 if j else 0
            free[conditions.fixed, c : c + (2 if j else 1)] = False
            self.blocks.append((conditions, np.asfortranarray(L)))
        self.extra = None
        if space is not None and space.knots:
            # Every added function is L2-orthogonal to the retained waves.
            # By periodic integration by parts this also decouples every
            # derivative product in the uniform reference energy.
            free[restriction(base, case, 3).fixed, self.core :] = False
            count = space.width - self.core
            ids = (m.indices[:, :, None] * count + np.arange(count)).reshape(len(m.indices), -1)
            blocked = np.flatnonzero(~free[:, self.core :].ravel())
            band = Band(ids, m.size * count, blocked)
            zeros = np.zeros_like(ids, dtype=float)
            args = space.args(base._args(case, 0.0))
            _, K = _harmonics.derivatives(zeros, *args, phi=space.phi[:, :, self.core :])
            self.extra = np.asfortranarray(cholesky_banded(band.assemble(K), lower=True))
        if omit_constant:
            free[:, 0] = False
        self.free = free
        self.size = int(free.sum())

    def expand(self, v):
        q = np.zeros(self.raw)
        q[self.free] = v
        for j, (bc, L) in enumerate(self.blocks):
            if j:
                c = 2 * j - 1
                x = ztbsv(len(L) - 1, L, q[:, c] - 1j * q[:, c + 1], lower=1, trans=2)
                x = bc.expand(x) * np.sqrt(2.0)
                q[:, c] = x.real
                q[:, c + 1] = -x.imag
            else:
                q[:, 0] = dtbsv(len(L) - 1, L, q[:, 0], lower=1, trans=1)
        self._tail(q, 1)
        return q

    def _tail(self, q, trans):
        L = self.extra
        if L is not None:
            z = q[:, self.core :]
            z[:] = dtbsv(len(L) - 1, L, z.ravel(), lower=1, trans=trans).reshape(z.shape)

    def constrain(self, w, *, keep_fixed=False):
        w = w.copy()
        for j, (bc, _) in enumerate(self.blocks):
            if j:
                c = 2 * j - 1
                for a, b, ratio in bc.ties:
                    w[a, c + 1] += ratio.imag * w[b, c]
                    w[a, c] -= ratio.imag * w[b, c + 1]
        if not keep_fixed:
            w[~self.free] = 0.0
        return w

    def adjoint(self, w):
        y = self.constrain(w)
        for j, (_, L) in enumerate(self.blocks):
            if j:
                c = 2 * j - 1
                x = np.sqrt(2.0) * ztbsv(len(L) - 1, L, y[:, c] - 1j * y[:, c + 1], lower=1)
                y[:, c] = x.real
                y[:, c + 1] = -x.imag
            else:
                y[:, 0] = dtbsv(len(L) - 1, L, y[:, 0], lower=1)
        self._tail(y, 0)
        return y[self.free]

    def squares(self, v):
        weights = np.zeros(self.raw)
        weights[self.free] = v**2
        weights = weights.sum(axis=0)
        return np.r_[weights[0], weights[1 : self.core : 2] + weights[2 : self.core : 2]]

    def fractions(self, v):
        weights = self.squares(v)
        return weights / np.dot(v, v)


class ModalCoordinates:
    """Assembly and reconstruction shared by full and cyclic perturbations."""

    if TYPE_CHECKING:
        metric: _Metric
        _mesh: Mesh
        _indices: np.ndarray
        joint: HarmonicMap | None

    def _scatter(self, local):
        values = local.reshape(-1, 12, self.metric.columns)
        total = np.zeros(self.metric.raw)
        total[self._indices[:, :6]] += values[:, :6]
        total[self._indices[:, 6:]] += values[:, 6:]
        return total

    def mode(self, v):
        amplitude = self.metric.expand(v)
        nodal = amplitude[self._mesh.translations]
        peak = float(np.max(abs(nodal)))
        if not peak:
            raise ArithmeticError("Mode has zero nodal translation. Refine the mesh.")
        local = None
        if self.joint:
            c = self.joint.direct(amplitude[self._indices] / peak)
            local = np.concatenate((c[..., :1], c[..., 1::2] - 1j * c[..., 2::2]), axis=-1)
        return _readonly(self.metric.fractions(v)), _readonly(amplitude / peak), local


class TrialSpace(ModalCoordinates):
    """Embed the solution in the perturbation space and test its imbalance."""

    def __init__(
        self, state: HarmonicSolution | Solution, orders, angles=None, *, metric=None, cutoff=None
    ):
        from tensyl.shells.results.solution import Solution

        self.orders = tuple(sorted(orders_tuple(orders)))
        repeat = gcd(*self.orders) or 1
        if isinstance(state, Solution):
            base = state.model
            retained = (0,)
            sectors = 0
            minimum = 1
        else:
            base = state.model.base
            retained = state.model.orders
            sectors = state.model.repeats // repeat
            minimum = state.model.angles * sectors
        indices = _harmonics.columns(retained, self.orders)
        required = max(2 * (self.orders[-1] + retained[-1]) // repeat + 1, minimum)
        if angles is None:
            angles = required
        if type(angles) is not int or angles < required:
            raise ValueError(f"Use at least {required} angles per perturbation sector.")
        self.angles = angles
        self._copies = gcd(sectors, angles)
        self._action: _action.Action | None = None
        m = base._mesh
        if metric is not None and state.case.axial_force and 1 in self.orders:
            # Validate the tilt condition when axial loading begins at
            # a nonzero increment. Valid supports preserve the same map.
            restriction(base, state.case, 1)
        self.space = (
            Angular(self.orders, repeat, angles)
            if isinstance(state, Solution)
            else state.model.space.extend(self.orders, angles, repeat, cutoff)
        )
        if self.space.knots:
            self._copies = sectors or 1
        self.metric = (
            _Metric(base, state.case, self.orders, space=self.space) if metric is None else metric
        )
        self.products = 0
        q = np.zeros(self.metric.raw)
        if isinstance(state, Solution):
            q[:, indices] = state._q.reshape(m.size, len(indices))
        else:
            q = self.space.transfer(state.model.space, state._q.reshape(m.size, -1))
        self.local = q[m.indices].reshape(len(m.indices), -1)
        self.args = base._args(state.case, 1.0)
        self.phi = self.space.phi
        linear = state.geometry == "linear"
        reference = np.zeros_like(self.local) if linear else self.local
        self.joint = (
            m.joints.harmonic(reference, self.phi, self.space.project) if m.joints else None
        )
        if self.joint and not linear:
            self.local = self.joint.local
        self._mesh = m
        self._indices = m.indices
        # Re-evaluate equilibrium against additional test functions.
        # Dead loads have no second variation.
        applied = np.zeros_like(q)
        if isinstance(state, Solution):
            applied[0, 0] = -state.case.axial_force / (2 * np.pi)
            applied[-6, 0] = state.case.axial_force / (2 * np.pi)
        elif any(getattr(a, "pattern", None) for a in state.loads):
            applied = (
                base.fourier(
                    orders=self.orders,
                    enrichment=state.model.enrichment,
                    loads=state.model.pattern_loads,
                )
                ._forces(state.case, state.loads)
                .reshape(q.shape)
            )
        else:
            applied[:, indices] = state.model._forces(state.case, state.loads).reshape(m.size, -1)[
                :, : len(indices)
            ]
        self._projection = Projection(m, self.orders, self.phi, cutoff=cutoff, space=self.space)
        self._temperature = state.case.delta_temperature
        if linear:
            raw = self._projection.residual(reference, self.args, self._temperature)
            raw = raw + self._projection.product(
                reference, self.local, base._args(state.case, 0.0), 0.0
            )
        else:
            raw = self._projection.residual(self.local, self.args, self._temperature)
        self.raw = raw
        if self.joint:
            raw = self.joint.adjoint(raw)
        imbalance = self.metric.constrain(self._scatter(raw) - applied)
        scale = max(
            base._load_scale(state.case), pair_peak(applied / base._scale[:, None], self.space.core)
        )
        self.force_scale = scale
        self._imbalance = imbalance
        self._retained = retained
        self._phase_error = np.max(abs(imbalance / base._scale[:, None]), axis=0) / (scale or 1.0)
        scaled = imbalance / base._scale[:, None] / (scale or 1.0)
        self._pairs = np.linalg.norm(
            scaled[:, 1 : self.space.core].reshape(m.size, -1, 2), axis=2
        ).max(axis=0)
        self._tail_peak = float(np.max(np.linalg.norm(scaled[:, self.space.core :], axis=1)))
        self.equilibrium_residual = pair_peak(imbalance / base._scale[:, None], self.space.core) / (
            scale or 1.0
        )

    def spectrum(self):
        """Summarize free residuals and their unloaded compliance weights by order."""
        import polars as pl

        x = self._phase_error[: self.space.core]
        cosine = np.r_[x[0], x[1::2]]
        sine = np.r_[0.0, x[2::2]]
        # The constrained imbalance has zeros in all eliminated slots.
        # Reapplying the constraint adjoint therefore leaves it unchanged.
        v = self.metric.adjoint(self._imbalance)
        energy = np.pi * self.metric.squares(v)
        table = pl.DataFrame(
            dict(
                order=self.orders,
                retained=np.isin(self.orders, self._retained),
                cosine=cosine,
                sine=sine,
                residual=np.r_[x[0], self._pairs],
                correction_energy=energy,
            )
        )
        if self.space.knots:
            table = table.vstack(
                pl.DataFrame(
                    [
                        dict(
                            order=None,
                            retained=True,
                            cosine=None,
                            sine=None,
                            residual=self._tail_peak,
                            correction_energy=max(0.0, np.pi * (v @ v) - sum(energy)),
                        )
                    ],
                    schema=table.schema,
                )
            )
        return table


class _Shifted(LinearOperator):
    """Translate eigenvalues for the iteration only. Keep the physical operator untouched."""

    def __init__(self, operator, shift):
        self.operator = operator
        self.shift = shift
        super().__init__(np.dtype(float), operator.shape)

    def _matvec(self, x):
        return self.operator @ x + self.shift * x


def extremal_vector(operator, *, largest, scale, start, tolerance, max_iterations, subspace=None):
    # A relative test at lambda near zero can return a well-converged
    # *second* mode. Move the sought end of the spectrum away from zero.
    # In the acreage metric the unloaded quotient is one. Two keeps both
    # the unloaded and critical spectra off zero on the usual load path.
    shifted = _Shifted(operator, (2.0 if largest else -2.0) * scale)
    try:
        _, vectors = eigsh(
            shifted,
            k=1,
            which="LA" if largest else "SA",
            v0=start,
            ncv=subspace,
            tol=tolerance * 0.2,
            maxiter=max_iterations,
        )
    except ArpackNoConvergence as exc:
        raise ArithmeticError("Stability mode iteration did not converge.") from exc
    return vectors[:, 0]


class CoupledTangent(TrialSpace, LinearOperator):
    """Apply Tᵀ K(current) T, with no global pairwise harmonic matrix."""

    def __init__(self, state: HarmonicSolution, orders, angles=None, *, metric=None, cutoff=None):
        if state.geometry != "nonlinear":
            raise ValueError("Use a nonlinear equilibrium before testing stability.")
        super().__init__(state, orders, angles, metric=metric, cutoff=cutoff)
        LinearOperator.__init__(self, np.dtype(float), (self.metric.size,) * 2)

    family_ratios: tuple[tuple[int, float], ...] = ()

    def work(self, witness):
        """Test the upper mode in this tangent using the shared load-path coordinates."""
        if self.orders != witness.orders:
            raise ValueError("Keep the same Fourier orders on both sides of the bracket.")
        v = witness._direction
        return float(v @ (self @ v) / (v @ v))

    def prepare(self):
        """Cache local physical stiffness only for repeated applications."""
        if self._action is None:
            self._action = _action.prepare(
                self._projection, self.local, self.args, self._temperature, self._copies
            )

    def _matvec(self, x):
        self.products += 1
        q = self.metric.expand(np.ravel(x))
        v = q[self._indices].reshape(self.local.shape)
        actions = _action.tangent_action(
            v,
            self.joint,
            self.raw,
            self._action,
            self._projection,
            self.local,
            self.args,
            self._temperature,
        )
        return self.metric.adjoint(self._scatter(actions))

    def minimum(self, *, tolerance: float = 1.0e-7, max_iterations: int = 200) -> CoupledStability:
        self.prepare()
        return minimum(self, tolerance, max_iterations, bool(self._projection.strips))


def minimum(operator, tolerance, max_iterations, zoned, *, family=False):
    """Find one least-work direction and check it against the unshifted operator."""
    if not 0.0 < tolerance < 1.0 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Use 0 < tolerance < 1 and a positive iteration limit.")
    v0 = np.random.default_rng(1343).standard_normal(operator.shape[0])
    # Close groups of sector modes can stall the default 20-vector
    # Lanczos restart. Give them more room on a zoned shell while
    # limiting the extra retained basis on a large problem.
    subspace = None
    if zoned:
        subspace = min(operator.shape[0], 72, max(20, (64 * 1024**2) // v0.nbytes))
    if operator.shape[0] < 2:
        raise ValueError("Too few unconstrained perturbations. Refine the meridian.")

    def search(width):
        return extremal_vector(
            operator,
            largest=False,
            scale=1.0,
            start=v0,
            tolerance=tolerance,
            max_iterations=max_iterations,
            subspace=width,
        )

    # Separating sector phases removes competing clusters. A smaller
    # restart space saves storage and products (benchmarks/cyclic.py).
    # Restore the wider basis for clusters within one family.
    first = min(24, subspace) if family and subspace else subspace
    # Small, lightly loaded shells can have a cluster very near the
    # unloaded quotient. On the six-element arc test even 72 vectors
    # sometimes stalled. A final unrestarted subspace costs at most
    # 768**2 doubles (4.5 MiB) for the basis, independent of larger runs.
    widths = [first]
    if first != subspace:
        widths.append(subspace)
    if operator.shape[0] <= 768 and subspace != operator.shape[0]:
        widths.append(operator.shape[0])
    if operator.shape[0] <= 768 and operator.space and operator.space.knots:
        # At unloaded and lightly loaded enriched states a dense cluster
        # at one can otherwise waste thousands of restarted products.
        widths = [operator.shape[0]]
    for width in widths:
        try:
            v = search(width)
            break
        except ArithmeticError as exc:
            if width == widths[-1] or not isinstance(exc.__cause__, ArpackNoConvergence):
                raise
    work = operator @ v
    ratio = float(np.dot(v, work) / np.dot(v, v))
    error = float(np.linalg.norm(work - ratio * v) / max(1.0, abs(ratio)))
    if not np.isfinite(error) or error > max(10 * tolerance, 1.0e-7):
        raise ArithmeticError(f"Unresolved coupled mode, residual {error:.3g}.")
    fractions, amplitude, local = operator.mode(v)
    return CoupledStability(
        operator.orders,
        operator.angles,
        ratio,
        error,
        operator.equilibrium_residual,
        operator.products,
        fractions,
        amplitude,
        operator._mesh,
        _readonly(v),
        local,
        _space=getattr(operator, "space", None),
    )
