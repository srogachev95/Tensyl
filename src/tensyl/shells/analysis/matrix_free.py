"""Tangent work about a bent equilibrium, by lower bands or matrix-free products."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import gcd
from typing import TYPE_CHECKING

import numpy as np
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

from tensyl.shells.element import harmonics
from tensyl.shells.element.mesh import Mesh
from tensyl.shells.results.resolution import (
    DEFAULT_THRESHOLDS,
    Resolution,
    SpacingLimits,
    mode_resolution,
)
from tensyl.shells.solve.lowest import lowest
from tensyl.shells.solve.metric import Metric
from tensyl.shells.system import action as tangent_action
from tensyl.shells.system import families, fourier
from tensyl.shells.system.angular import Angular
from tensyl.shells.system.fourier import orders_tuple, restriction
from tensyl.shells.system.projection import Projection
from tensyl.wall.state import _readonly, _real

if TYPE_CHECKING:
    from tensyl.shells.analysis.accuracy import Convergence
    from tensyl.shells.element.joint import HarmonicMap
    from tensyl.shells.solution import Solution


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
    def dominant_order(self) -> int | None:
        """Largest ordinary Fourier energy contribution, or None for edge motion alone."""
        if not np.any(self.energy_fractions):
            return None
        return self.orders[int(np.argmax(self.energy_fractions))]

    def resolution(
        self, *, thresholds: SpacingLimits = DEFAULT_THRESHOLDS
    ) -> tuple[Resolution, ...]:
        """Measure the combined shape including both phases of every trial order."""
        q = self._amplitude
        if q.shape[1] % 2 == 0:
            q = np.pad(q, ((0, 0), (0, 1)))
        complex_q = np.column_stack((q[:, 0], q[:, 1::2] - 1j * q[:, 2::2]))
        return mode_resolution(
            self._mesh, self.orders, complex_q, thresholds, local=self._local, space=self._space
        )

    def at(self, theta):
        """Relative nodal perturbation in axial, radial, positive azimuthal order."""
        basis = (
            self._space.at(_real(theta, "theta"))
            if self._space
            else harmonics.basis(self.orders, _real(theta, "theta"))
        )
        nodal = self.coefficients
        return np.einsum("...k,ijk->...ij", basis[..., 0, :], nodal)


@dataclass(frozen=True, slots=True, eq=False)
class CoupledStability(HarmonicShape):
    """Lowest computed ratio of current to unstressed elastic tangent work.

    A negative ratio witnesses instability. A finite bound gives a
    lower bound on the ratio in the tested space. Matrix-free iteration
    supplies no bound. Check the residual on that wider space before
    treating the input as an equilibrium.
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
    bound: float | None = None


class ModalCoordinates:
    """Assembly and reconstruction shared by full and cyclic perturbations."""

    if TYPE_CHECKING:
        metric: Metric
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

    def __init__(self, state: Solution, orders, angles=None, *, metric=None, cutoff=None):

        self.orders = tuple(sorted(orders_tuple(orders)))
        repeat = gcd(*self.orders) or 1
        if not state.model.coupled:
            base = state.model
            retained = (0,)
            sectors = 0
            minimum = 1
        else:
            base = state.model.base
            retained = state.model.orders
            sectors = state.model.repeats // repeat
            minimum = state.model.angles * sectors
        indices = harmonics.columns(retained, self.orders)
        required = max(2 * (self.orders[-1] + retained[-1]) // repeat + 1, minimum)
        if angles is None:
            angles = required
        if type(angles) is not int or angles < required:
            raise ValueError(f"Use at least {required} angles per perturbation sector.")
        self.angles = angles
        self._copies = gcd(sectors, angles)
        self._action: tangent_action.Action | None = None
        m = base._mesh
        if metric is not None and state.case.axial_force and 1 in self.orders:
            # Validate the tilt condition when axial loading begins at
            # a nonzero increment. Valid supports preserve the same map.
            restriction(base, state.case, 1)
        self.space = (
            Angular(self.orders, repeat, angles)
            if not state.model.coupled
            else state.model.space.extend(self.orders, angles, repeat, cutoff)
        )
        if self.space.knots:
            self._copies = sectors or 1
        self.metric = (
            Metric(base, state.case, self.orders, space=self.space) if metric is None else metric
        )
        self.products = 0
        q = np.zeros(self.metric.raw)
        if not state.model.coupled:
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
        if not state.model.coupled:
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
            raw = self._projection.initial_force(self.args, self._temperature, reference)
            unloaded = base._args(state.case, 0.0)
            if self.space.released:
                raw += tangent_action.linear_product(self._projection, unloaded, self.local)
            else:
                raw += self._projection.product(reference, self.local, unloaded, 0.0)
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
    """Apply Tᵀ K(current) T or assemble its constrained physical pencil."""

    def __init__(self, state: Solution, orders, angles=None, *, metric=None, cutoff=None):
        if state.geometry != "nonlinear":
            raise ValueError("Use a nonlinear equilibrium before testing stability.")
        super().__init__(state, orders, angles, metric=metric, cutoff=cutoff)
        self._base = state.model.base if state.model.coupled else state.model
        self._case = state.case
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
            self._action = tangent_action.prepare(
                self._projection, self.local, self.args, self._temperature, self._copies
            )

    def _matvec(self, x):
        self.products += 1
        q = self.metric.expand(np.ravel(x))
        v = q[self._indices].reshape(self.local.shape)
        actions = tangent_action.tangent_action(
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

    def bands(self, *, current_only=False, space=None):
        """Constrain a trial family to the same free motion as the acreage metric."""
        space = self.space if space is None else space
        band = self._base._band
        if families.band_bytes(band.size, space.width, span=band.width) > 1024**3:
            return None
        fixed, ties = families.constraints(
            self._base, self._case, space, omit_constant=bool(space.phase)
        )
        # A folded cache repeats the Hessian over several sectors. Band
        # assembly pairs each basis row with its own integration weight.
        return tangent_action.bands(
            self._projection,
            self.local,
            self.args,
            self._temperature,
            self._base._args(self._case, 0.0),
            self._indices,
            space,
            fixed,
            ties,
            joint=self.joint,
            force=self.raw,
            cache=self._action if self._copies == 1 else None,
            acreage=True,
            current_only=current_only,
        )

    def positive(self) -> bool | None:
        """Test the tangent sign without computing a mode if the band fits."""
        return positive(self)

    def minimum(
        self,
        *,
        tolerance: float = 1.0e-7,
        max_iterations: int = 200,
        near: CoupledStability | None = None,
    ) -> CoupledStability:
        return minimum(self, tolerance, max_iterations, bool(self._projection.strips), near=near)


def positive(operator) -> bool | None:
    bands = operator.bands(current_only=True)
    return None if bands is None else fourier.positive(bands[0])


def _iterate(operator, tolerance, max_iterations, zoned, family, near):
    if isinstance(operator, CoupledTangent):
        operator.prepare()
    v0 = np.random.default_rng(1343).standard_normal(operator.shape[0])
    if near is not None:
        # Keep a component in every order even if the previous mode
        # belongs to an invariant subspace of the new tangent.
        v = operator.metric.reduce(near._amplitude)
        v0 = v + 0.01 * np.linalg.norm(v) * v0 / np.linalg.norm(v0)
    # Close groups of sector modes can stall the default 20-vector
    # Lanczos restart. Give them more room on a zoned shell while
    # limiting the extra retained basis on a large problem.
    subspace = None
    if zoned:
        subspace = min(operator.shape[0], 72, max(20, (64 * 1024**2) // v0.nbytes))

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
            return search(width)
        except ArithmeticError as exc:
            if width == widths[-1] or not isinstance(exc.__cause__, ArpackNoConvergence):
                raise


def minimum(operator, tolerance, max_iterations, zoned, *, family=False, near=None):
    """Find one least-work direction and check it against the unshifted operator."""
    if not 0.0 < tolerance < 1.0 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Use 0 < tolerance < 1 and a positive iteration limit.")
    if operator.shape[0] < 2:
        raise ValueError("Too few unconstrained perturbations. Refine the meridian.")
    metric = operator.metric
    if near is not None and (
        near.orders != operator.orders
        or near._amplitude.shape != metric.raw
        or (near._space is not None and near._space.phase != operator.space.phase)
    ):
        near = None
    bands = operator.bands()
    bound = None
    if bands is None:
        v = _iterate(operator, tolerance, max_iterations, zoned, family, near)
    else:
        mode = lowest(
            *bands,
            # Lightly loaded modes cluster at the unloaded quotient.
            # A higher starting shift is safe because lowest tests it.
            below=near.ratio if near is not None else 1.0 - 1e-6,
            start=near._amplitude[metric.free] if near is not None else None,
            tolerance=min(1e-9, 0.1 * tolerance),
            max_iterations=max_iterations,
        )
        bound = mode.bound
        operator.products += mode.products
        amplitude = np.zeros(metric.raw)
        amplitude[metric.free] = mode.vector
        v = metric.reduce(amplitude)
        del bands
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
        bound=bound,
    )
