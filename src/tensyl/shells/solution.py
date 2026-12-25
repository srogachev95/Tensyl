"""Recover section strains at actual stations from converged displacements."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core.typing import FloatArray
from tensyl.core.validity import ValidityThresholds
from tensyl.shells.drawing.lands import section_at
from tensyl.shells.drawing.loads import Case
from tensyl.shells.element import _harmonics
from tensyl.shells.results.resolution import DEFAULT_THRESHOLDS
from tensyl.shells.results.sampling import FieldQueries, _pressure
from tensyl.shells.results.solution import ShellState, _strain, station
from tensyl.shells.system import _angular
from tensyl.walls.state import _readonly, _real

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.analysis.accuracy import Convergence
    from tensyl.shells.analysis.cyclic import CyclicStability
    from tensyl.shells.analysis.enrichment import Enrichment
    from tensyl.shells.analysis.prestress import LinearBuckling
    from tensyl.shells.analysis.sensitivity import Linearization
    from tensyl.shells.analysis.variable import Parameter
    from tensyl.shells.drawing.lands import Region
    from tensyl.shells.drawing.loads import Joint, RingReaction
    from tensyl.shells.model import Model
    from tensyl.shells.results.probe import Peak, Probe


@dataclass(frozen=True, slots=True, eq=False)
class Solution(FieldQueries):
    """One equilibrium on the selected mesh and angular space.

    positive_definite describes only the retained space. It can be unknown
    for a matrix-free solve or a nonsymmetric tangent. For explicit rings
    use connection(name) to recover the signed branch actions. On a chain,
    reactions contains the integrated generalized actions at the cuts.
    """

    model: Model = field(repr=False)
    case: Case
    loads: tuple
    geometry: Literal["linear", "nonlinear"]
    q: FloatArray = field(repr=False)
    iterations: int
    residual: float
    positive_definite: bool | None
    correction: float | None = None
    _reactions: FloatArray | None = field(default=None, repr=False)
    support_reactions: Mapping[Joint, RingReaction] = field(default_factory=dict, repr=False)
    _tangent: Any = field(default=None, repr=False)
    evaluation: Any = field(default=None, repr=False)
    products: int = 0
    convergence: Convergence | None = None

    @property
    def reactions(self) -> FloatArray:
        """Integrated generalized actions at the start and end cuts of a chain."""
        if self._reactions is None:
            raise ValueError("Use connection(name) for the actions at an explicit ring.")
        return self._reactions

    @property
    def _q(self) -> FloatArray:
        return self.q.ravel()

    @property
    def solver(self) -> str:
        return "krylov" if self._tangent is None and not self.model.is_graph else "direct"

    @property
    def displacements(self) -> FloatArray:
        """Mean nodal displacement in axial, radial and azimuthal order."""
        return self.amplitude(0)

    def _local(self) -> np.ndarray:
        model = self.model
        if model.is_graph:
            raw = self.evaluation.mapping.local
        else:
            mesh = model.base._mesh
            raw = self.q.reshape(-1, model.width)[mesh.indices]
            if mesh.joints and self.geometry == "nonlinear":
                if not model.coupled:
                    return mesh.joints.axis(raw[..., 0]).local
                return mesh.joints.harmonic(raw, model._phi, model.space.project).local
        return raw[..., 0] if model.width == 1 else raw

    def at(
        self,
        part: str,
        *,
        u: ArrayLike,
        theta: ArrayLike = 0.0,
        side: Literal["left", "right"] = "right",
        region: Region | None = None,
    ) -> ShellState:
        """Recover at part fractions u and angles theta in radians, with broadcasting.

        Select a part and a side for discontinuous curvature. Use region
        at a land edge. Coupled harmonics require a station away from a pole.
        """
        coordinates, angles = np.broadcast_arrays(_real(u, "u"), _real(theta, "theta"))
        model = self.model
        coords, pos, shell, ref, shape, elements = station(
            model.base, part, u=coordinates, side=side
        )
        if not model.is_graph and not model.coupled and region is not None:
            raise ValueError("Choose a region only on a part with longitudinal lands.")
        section, region = section_at(shell, shell.regions, coords, pos.radius, angles, region)
        q = self._local()[elements]
        linear = self.geometry == "linear"
        if model.width == 1:
            value = np.einsum("aijk,ak->aij", shape[:, 0], q)
            eta = _strain(value, ref[:, 0], linear)
        else:
            if np.any(ref[:, 0, 0] == 0):
                raise ValueError("Sample coupled strains away from the exact pole.")
            t = (
                _angular.side_angles(shell.regions, pos.radius, angles, region)
                if model.space.knots
                else angles
            )
            v = np.einsum("aijk,akm->aijm", shape[:, 0], q)
            eta, value = _harmonics.response(v, ref[:, 0], model.space, t.ravel(), self.geometry)
        disp = value[:, 0, :].reshape(coords.shape + (3,))
        if model.is_graph:
            pressure = self.evaluation.work.at(
                part, pos.x, pos.x if linear else pos.x + disp[..., 0]
            )["total"]
        else:
            pressure = _pressure(self, np.ravel(pos.x), ref[:, 0], value).reshape(coords.shape)
        eta = eta.reshape(coords.shape + (6,))
        state = section.evaluate(
            strain=eta[..., :3],
            curvature=eta[..., 3:],
            delta_temperature=self.case.delta_temperature,
        )
        return ShellState(
            state.section,
            state.strain,
            state.curvature,
            state.membrane_force,
            state.moment,
            state.delta_temperature,
            part,
            _readonly(coords),
            _readonly(np.asarray(pos.x)),
            _readonly(np.asarray(pos.radius)),
            _readonly(disp),
            _readonly(angles.copy()),
            _readonly(pressure),
            region,
        )

    def buckling(self, increment: Case, **options):
        """Reapply the equilibrated case as a fixed preload and scale the increment."""
        return self.model.buckling(
            increment, preload=self.case, preload_loads=self.loads, **options
        )

    def pickup(
        self,
        part: str,
        *,
        u: ArrayLike,
        side: Literal["left", "right"] = "right",
        by_land: bool = False,
        quadrature: int = 0,
    ) -> pl.DataFrame:
        """Integrate signed N11 over land and acreage at one or more stations.

        pickup is the ratio of arc means. land_share is the fraction of
        integrated meridional force carried by the lands. Null values flag
        near cancellation. These forces use the reference circumference.
        With finite rotations they differ from projected axial reactions.
        by_land gives each distinct land the adjacent half panels, with
        copies counting equivalent patches in the full circle. quadrature
        raises the minimum Gauss count on each land and half panel.
        """
        from tensyl.shells.results.pickup import pickup

        return pickup(self, part, u, side, by_land, quadrature)

    def equilibrium_error(self, *, orders: Iterable[int], angles: int | None = None) -> float:
        """Check normalized force imbalance in a richer space without extracting a mode.

        Include the original orders. Add higher harmonics compatible with
        the equilibrium symmetry to expose truncation. This is the same
        residual reported by stability() on the selected angular space.
        """
        if not self.model.coupled:
            raise ValueError("Use a coupled Fourier chain for this check.")
        from tensyl.shells.analysis._matrix_free import TrialSpace

        return TrialSpace(self, orders, angles).equilibrium_residual

    def equilibrium_spectrum(
        self, *, orders: Iterable[int], angles: int | None = None
    ) -> pl.DataFrame:
        """Test each order for unsatisfied work, including the retained orders.

        cosine and sine are normalized free force maxima. residual is
        the largest co-located phase norm. A null order denotes the edge group.
        correction_energy is the full-circle
        energy of a correction using the uniform unloaded wall, in
        force times length. This diagnostic cannot bound a local stress.
        """
        if not self.model.coupled:
            raise ValueError("Use a coupled Fourier chain for this check.")
        from tensyl.shells.analysis._matrix_free import TrialSpace

        return TrialSpace(self, orders, angles).spectrum()

    def enrich(
        self,
        *,
        through: int,
        guard: int = 3,
        add: int = 2,
        max_steps: int = 8,
        probes: Mapping[str, Probe | Peak] | None = None,
        rtol: float = 1.0e-3,
        atol: Mapping[str, float] | None = None,
        equilibrium_tolerance: float = 1.0e-5,
        tolerance: float = 1.0e-9,
        solver: Literal["direct", "krylov"] = "krylov",
    ) -> Enrichment:
        """Add unresolved orders, reserving higher harmonics for a separate check.

        through is the maximum admissible order, a multiple of repeats.
        Check guard additional multiples beyond it. Each step adds up
        to add harmonics, starting with the largest free force residual.
        Optional responses must settle between successive solutions, with
        per-response absolute tolerances in their respective units.
        """
        if not self.model.coupled:
            raise ValueError("Use a coupled Fourier chain for this check.")
        from tensyl.shells.analysis.enrichment import enrich

        return enrich(
            self,
            through,
            guard,
            add,
            max_steps,
            probes,
            rtol,
            atol,
            equilibrium_tolerance,
            tolerance,
            solver,
        )

    def cyclic_stability(
        self,
        *,
        orders: Iterable[int],
        angles: int | None = None,
        tolerance: float = 1e-7,
        max_iterations: int = 200,
    ) -> CyclicStability:
        """Resolve each sector phase separately and compare their lowest work ratios.

        Supply all equilibrium orders and any symmetry-breaking orders
        to test. angles counts points in one *equilibrium* sector.
        Check equilibrium_residual and refine the requested orders.
        The returned modes use both sine and cosine coefficients.
        """
        if not self.model.coupled:
            raise ValueError("Use a coupled Fourier chain for this check.")
        from tensyl.shells.analysis.cyclic import cyclic_stability

        return cyclic_stability(self, orders, angles, tolerance, max_iterations)

    def stability(
        self,
        *,
        orders: Iterable[int] | None = None,
        accuracy=None,
        angles: int | None = None,
        tolerance: float = 1.0e-7,
        max_iterations: int = 200,
    ):
        """Estimate the smallest tangent-to-elastic work ratio over coupled orders.

        Include the equilibrium orders and extend them to check short waves.
        Inspect equilibrium_residual before using the stability estimate.
        """
        if self.model.is_graph:
            from tensyl.shells.analysis._spectrum import screen

            return screen(self, orders, accuracy)
        if not self.model.coupled:
            from tensyl.shells.analysis.accuracy import limits
            from tensyl.shells.analysis.stability import StabilityCheck
            from tensyl.shells.system._fourier import FourierTangent, orders_tuple

            scan = orders_tuple(range(limits(accuracy).max_order + 1) if orders is None else orders)
            return StabilityCheck(scan, FourierTangent(self).unstable(scan))
        from tensyl.shells.analysis._matrix_free import CoupledTangent

        if orders is None:
            from tensyl.shells.analysis._refinement import mode_check

            return mode_check(
                self,
                accuracy,
                lambda trial: self.stability(
                    orders=trial, angles=angles, tolerance=tolerance, max_iterations=max_iterations
                ),
            )
        return CoupledTangent(self, orders, angles).minimum(
            tolerance=tolerance, max_iterations=max_iterations
        )

    def amplitude(self, order: int) -> np.ndarray:
        """Nodal displacement vector q_n for Re(q_n exp(i n theta)), in x,r,theta."""
        if order not in self.model.orders:
            raise ValueError(f"Order {order} was not retained. Choose from {self.model.orders}.")
        i = self.model.orders.index(order)
        raw = self.evaluation.mapping.raw if self.model.is_graph else self.q
        q = raw.reshape((-1, self.model.width))[self.model.base._mesh.translations]
        if i == 0:
            return _readonly(q[..., 0])
        amplitude = q[..., 2 * i - 1] - 1j * q[..., 2 * i]
        amplitude.setflags(write=False)
        return amplitude

    def pressure(self, part, *, u, theta=0.0):
        """Resolved side pressures, test increment and signed differential."""
        if not self.model.is_graph:
            return {"total": self.at(part, u=u, theta=theta).pressure}
        # Pressure is continuous across a change in stock. No section
        # selection is needed, even for a vector crossing several edges.
        coords, t = np.broadcast_arrays(np.asarray(u, float), np.asarray(theta, float))
        _, pos, _, _, shape, indices = station(self.model, part, u=coords, side="right")
        x = pos.x
        if self.geometry != "linear":
            axial = np.einsum(
                "ai,aik,ak->a",
                shape[:, 0, 0, 0],
                self.evaluation.mapping.local[indices],
                self.model.space.at(t.ravel())[:, 0],
            )
            x = x + axial.reshape(coords.shape)
        return self.evaluation.work.at(part, pos.x, x)

    @property
    def findings(self):
        angular = (
            ()
            if not self.convergence or self.convergence.resolved
            else ("harmonic_" + self.convergence.status,)
        )
        if not self.model.is_graph:
            return angular
        return angular + tuple(
            f"unassigned_gap:{p}:{q}:{a}:{b}" for p, q, (a, b) in self.model.boundary.gaps
        )

    @property
    def liquids(self):
        return self.evaluation.work.liquids if self.model.is_graph else {}

    def volume_change(self, cavity=None):
        """Change in a named cavity on the deformed stage."""
        if not self.model.is_graph:
            if cavity is not None:
                raise ValueError("A chain has a single implicit volume.")
            return super(Solution, self).volume_change()
        if cavity not in self.model.layout.volumes:
            raise ValueError("Supply the cavity name.")
        return (
            self.model.boundary.volume(cavity, self.evaluation.mapping.raw)
            - self.model.layout.volumes[cavity]
        )

    def first_moment_change(self):
        if not self.model.is_graph:
            return super(Solution, self).first_moment_change()
        raise NotImplementedError("Use the resolved stage pressure forces for the named cavities.")

    def joints(self, *, angles=None):
        if not self.model.is_graph:
            return super(Solution, self).joints(angles=angles)
        import polars as pl

        t = (
            np.arange(angles or max(1, 8 * max(self.model.orders)))
            * 2
            * np.pi
            / (angles or max(1, 8 * max(self.model.orders)))
        )
        return pl.concat(
            [
                self.connection(name).at(theta=t).with_columns(ring=pl.lit(name))
                for name in self.model.layout.rings
            ],
            how="diagonal_relaxed",
        )

    def connection(self, name):
        if not self.model.is_graph:
            raise ValueError("Branch actions require explicit rings.")
        from tensyl.shells.analysis.stage import Connection

        return Connection(self, name)

    def linear_buckling(
        self,
        *,
        orders: Iterable[int] | None = None,
        accuracy=None,
        angles: int | None = None,
        tolerance: float = 1.0e-5,
        max_iterations: int = 1200,
        equilibrium_tolerance: float = 1.0e-5,
    ) -> LinearBuckling:
        """Scale the frozen resultants from a geometry="linear" solution.

        Include order zero and all retained harmonics. The elastic
        stiffness and pressure variation are evaluated at the reference
        geometry. Scale every action together. For fixed preload or
        evolving geometry use the prepared model's buckling() path.
        """
        if self.model.is_graph:
            raise ValueError(
                "Use model.capability(test, method='linear', preload=case, orders=...)."
            )
        from tensyl.shells.analysis.prestress import predict

        if orders is None:
            from tensyl.shells.analysis._refinement import mode_check

            return mode_check(
                self,
                accuracy,
                lambda trial: predict(
                    self, trial, angles, tolerance, max_iterations, equilibrium_tolerance
                ),
            )
        return predict(self, orders, angles, tolerance, max_iterations, equilibrium_tolerance)

    def linearize(
        self,
        probes: Mapping[str, Probe],
        *,
        wrt: Iterable[Parameter] | Parameter | None = None,
        method: Literal["auto", "adjoint", "direct"] = "auto",
        step: float = 1e-5,
    ) -> Linearization:
        """Return the fixed-station response Jacobian, one row per named probe.

        Defaults to all drawing dimensions. Add pressure, pressure_gradient, axial_force,
        extension, delta_temperature or load.i.scale when admissible.
        Pass DesignVariable instances to change the meridian or couple
        dimensions at fixed supports, orders and part fractions.
        Use on a regular branch. Check stability and scaling separately.
        """
        if self.model.is_graph:
            from tensyl.shells.analysis._stage_gradient import linearize as graph_linearize

            if method not in ("auto", "direct"):
                raise ValueError("Use direct sensitivity solves for a stage.")
            return graph_linearize(self, probes, wrt, step)
        from tensyl.shells.analysis.sensitivity import linearize

        return linearize(self, probes, wrt=wrt, method=method)

    def strength(
        self,
        *,
        samples_per_element: int = 4,
        angles: int | None = None,
        axes: Literal["wall", "material"] = "wall",
        thresholds: ValidityThresholds = DEFAULT_THRESHOLDS,
    ) -> pl.DataFrame:
        """Sample member, skin and resultant extremes in one equilibrated case."""
        from tensyl.shells.results.strength import strength

        return strength(
            self,
            samples_per_element=samples_per_element,
            angles=angles,
            axes=axes,
            thresholds=thresholds,
        )
