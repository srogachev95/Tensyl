"""Nonlinear equilibrium of a small set of coupled circumferential harmonics."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from math import gcd
from typing import TYPE_CHECKING, Literal

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core.typing import FloatArray
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.drawing.lands import Region, section_at
from tensyl.shells.drawing.loads import Case, Joint, RingAction
from tensyl.shells.element import _harmonics
from tensyl.shells.results.sampling import FieldQueries, _pressure
from tensyl.shells.results.solution import ShellState, Solution, station
from tensyl.shells.solve._newton import iterate
from tensyl.shells.system import _angular
from tensyl.shells.system._band import Band
from tensyl.shells.system._fourier import orders_tuple, restriction
from tensyl.shells.system._projection import Projection
from tensyl.walls.state import _readonly, _real

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.analysis._coupled_path import CoupledBuckling
    from tensyl.shells.analysis._matrix_free import CoupledStability
    from tensyl.shells.analysis.continuation import EquilibriumPath
    from tensyl.shells.analysis.cyclic import CyclicStability
    from tensyl.shells.analysis.enrichment import Enrichment
    from tensyl.shells.analysis.equilibrium import PreparedAssembly
    from tensyl.shells.drawing.loads import Joint, RingReaction
    from tensyl.shells.results.probe import Peak, Probe


class _Layout:
    """Node-major harmonic blocks. Ties at poles relate sine and cosine terms."""

    def __init__(self, model: PreparedAssembly, case: Case, orders):
        m = model._mesh
        width = 2 * len(orders) - 1
        self.width = width
        self.metric = None
        self.size = m.size * width
        self.ties = []
        fixed = []
        for j, n in enumerate(orders):
            block = restriction(model, case, n)
            if not j:
                fixed.extend(block.fixed * width)
                continue
            c = 2 * j - 1
            fixed.extend(block.fixed * width + c)
            fixed.extend(block.fixed * width + c + 1)
            # Re((c-i s) exp(i n theta)). A factor i*r relates the real
            # and imaginary parts with opposite signs.
            for a, b, ratio in block.ties:
                self.ties.extend(
                    [
                        (a * width + c + 1, b * width + c, ratio.imag),
                        (a * width + c, b * width + c + 1, -ratio.imag),
                    ]
                )
        indices = (width * m.indices[:, :, None] + np.arange(width)).reshape(len(m.indices), -1)
        self.band = Band(indices, self.size, np.asarray(sorted(fixed), dtype=int))

    def expand(self, q):
        if not self.ties:
            return q
        q = q.copy()
        for kept, removed, ratio in self.ties:
            q[removed] = ratio * q[kept]
        return q

    def reduce(self, forces, K):
        if not self.ties:
            return forces, K
        forces = forces.copy()
        K = K.copy()
        for kept, removed, ratio in self.ties:
            e = 0 if kept < 6 * self.width else -1
            a, b = np.searchsorted(self.band.indices[e], [kept, removed])
            forces[e, a] += ratio * forces[e, b]
            K[e, :, a] += ratio * K[e, :, b]
            K[e, a, :] += ratio * K[e, b, :]
        return forces, K


@dataclass(frozen=True, slots=True, eq=False)
class HarmonicSolution(FieldQueries):
    """One finite Fourier equilibrium, with both phases at every nonzero order.

    positive_definite refers to the retained coupled subspace. Higher
    orders can still contain unstable modes. For nonlinear Krylov
    equilibrium the sign is unknown (None). Use stability() to test it.
    products counts Krylov tangent applications. Reactions are generalized
    forces at the two cuts, conjugate to 1, cos, sin, ... in model order.
    """

    model: HarmonicModel = field(repr=False)
    case: Case
    loads: tuple[RingAction, ...]
    geometry: Literal["linear", "nonlinear"]
    iterations: int
    residual: float
    correction: float
    positive_definite: bool | None
    reactions: FloatArray = field(repr=False)
    support_reactions: Mapping[Joint, RingReaction] = field(repr=False)
    _q: FloatArray = field(repr=False)
    _tangent: FloatArray | None = field(repr=False)
    products: int = 0
    convergence: Convergence | None = None

    @property
    def solver(self) -> str:
        return "krylov" if self._tangent is None else "direct"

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

    def stability(
        self,
        *,
        orders: Iterable[int] | None = None,
        accuracy=None,
        angles: int | None = None,
        tolerance: float = 1.0e-7,
        max_iterations: int = 200,
    ) -> CoupledStability:
        """Estimate the smallest tangent-to-elastic work ratio over coupled orders.

        Include the equilibrium orders and extend them to check short waves.
        Inspect equilibrium_residual before using the stability estimate.
        """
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
        from tensyl.shells.analysis.cyclic import cyclic_stability

        return cyclic_stability(self, orders, angles, tolerance, max_iterations)

    def amplitude(self, order: int) -> np.ndarray:
        """Nodal displacement vector q_n for Re(q_n exp(i n theta)), in x,r,theta."""
        if order not in self.model.orders:
            raise ValueError(f"Order {order} was not retained. Choose from {self.model.orders}.")
        i = self.model.orders.index(order)
        q = self._q.reshape((-1, self.model.width))[self.model.base._mesh.translations]
        if i == 0:
            return _readonly(q[..., 0])
        amplitude = q[..., 2 * i - 1] - 1j * q[..., 2 * i]
        amplitude.setflags(write=False)
        return amplitude

    def _local(self):
        m = self.model.base._mesh
        raw = self._q.reshape(-1, self.model.width)[m.indices]
        if m.joints and self.geometry == "nonlinear":
            return m.joints.harmonic(raw, self.model._phi, self.model.space.project).local
        return raw

    def at(
        self,
        part: str,
        *,
        u: ArrayLike,
        theta: ArrayLike,
        side: Literal["left", "right"] = "right",
        region: Region | None = None,
    ) -> ShellState:
        """Sample in physical space before computing strains. u and theta broadcast.

        Use radians for theta. The meridional basis at a pole is undefined
        for general harmonics, so request a station away from the exact pole.
        A vector of stations must share one physical section. The land
        owns both edges by default. At an edge use region="acreage" to
        read the one-sided value from the adjacent panel.
        """
        coordinates, angles = np.broadcast_arrays(_real(u, "u"), _real(theta, "theta"))
        base = self.model.base
        coords, positions, shell, ref, shape, elements = station(
            base, part, u=coordinates, side=side
        )
        if np.any(ref[:, 0, 0] == 0.0):
            raise ValueError("Sample coupled strains away from the exact pole.")
        q = self._local()[elements]
        value = np.einsum("aijk,akm->aijm", shape[:, 0], q)
        section, region = section_at(shell, shell.regions, coords, positions.radius, angles, region)
        t = (
            _angular.side_angles(shell.regions, positions.radius, angles, region)
            if self.model.space.knots
            else angles
        )
        eta, field = _harmonics.response(
            value, ref[:, 0], self.model.space, t.ravel(), self.geometry
        )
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
            _readonly(np.asarray(positions.x)),
            _readonly(np.asarray(positions.radius)),
            _readonly(field[..., 0, :].reshape(coords.shape + (3,))),
            _readonly(angles.copy()),
            _readonly(
                _pressure(self, np.ravel(positions.x), ref[:, 0], field).reshape(coords.shape)
            ),
            region,
        )


class HarmonicModel:
    """Fixed Fourier space on a prepared meridian, built with model.fourier()."""

    def __init__(
        self,
        base: PreparedAssembly,
        orders: Iterable[int],
        angles: int | None,
        *,
        enrichment="off",
        loads=(),
    ):
        self.base = base
        self.orders = tuple(sorted(orders_tuple(orders)))
        if self.orders[0] != 0 or len(self.orders) < 2:
            raise ValueError("Include order zero and at least one positive Fourier order.")
        self.width = 2 * len(self.orders) - 1
        self.repeats = gcd(*self.orders)
        # Integrate quartic membrane terms exactly on the repeated sector.
        # The normalized normal makes bending nonpolynomial. Refine angles.
        minimum = 4 * self.orders[-1] // self.repeats + 1
        if angles is None:
            angles = minimum
        if type(angles) is not int or angles < minimum:
            raise ValueError(f"Use at least {minimum} angles per repeated sector.")
        self.angles = angles
        self.enrichment = _angular.policy(enrichment)
        self.pattern_loads = tuple(loads)
        owners = []
        knots = (
            ()
            if self.enrichment == "off"
            else _angular.edges(base, self.repeats, self.pattern_loads, owners=owners)
        )
        self.space = _angular.Angular(self.orders, self.repeats, angles, knots, owners=owners)
        self.width = self.space.width
        self._phi = self.space.phi
        self.regions = base.assembly.region_map
        for (name, label), band in self.regions.items():
            if f"{name}.{label}" in base.assembly.parts:
                raise ValueError(f"Part name {name}.{label} conflicts with a region.")
            if band.count % self.repeats:
                raise ValueError(f"Part {name!r} does not repeat on the selected angular sector.")
        self.mass = base.assembly.mass
        self._projection = Projection(base._mesh, self.orders, self._phi, space=self.space)
        self._layouts: dict[tuple[bool, bool], _Layout] = {}
        self._linear = None

    def __repr__(self):
        return f"HarmonicModel(orders={self.orders}, angles={self.angles}, repeats={self.repeats})"

    @property
    def dimensions(self) -> dict[str, float]:
        """Continuous drawing parameters, including part.region.dimension."""
        return self.base.dimensions

    def resize(self, dimensions: Mapping[str, float]) -> HarmonicModel:
        """Keep the original discretization for a comparison between drawings."""
        return self.base.resize(dimensions).fourier(
            orders=self.orders,
            angles=self.angles,
            enrichment=self.enrichment,
            loads=self.pattern_loads,
        )

    def mass_gradient(self) -> dict[str, float]:
        """Reference mass derivative accounting for displaced acreage."""
        return self.base.mass_gradient()

    def _layout(self, case):
        key = (case.caps, bool(case.axial_force))
        if key not in self._layouts:
            self._layouts[key] = _Layout(self.base, case, self.space.constraints)
        return self._layouts[key]

    def _ring(self, load):
        base = self.base
        if not isinstance(load, RingAction):
            raise TypeError("Use BendingMoment, LateralForce, Torque or RingLoad.")
        at = load.at
        if isinstance(at, Joint):
            idx = at._node(base._mesh)
            edge = base.supports.get(at)
        else:
            idx = 0 if at == "start" else -1
            edge = base.start if idx == 0 else base.end
            if edge is None:
                raise ValueError(f"The {at} is a pole. Apply ring loads at an open cut or joint.")
        return idx, edge, load._ring(float(base._mesh.nodes[idx, 1]))

    def _forces(self, case, loads):
        base = self.base
        force = np.zeros((base._mesh.size, self.width))
        force[0, 0] = -case.axial_force / (2 * np.pi)
        force[-6, 0] = case.axial_force / (2 * np.pi)
        cuts = [e for e in (base.start, base.end, *base.supports.values()) if e is not None]
        lateral = sum(e.radial or e.circumferential for e in cuts)
        tilt = case.caps or any(e.axial or e.rotation for e in cuts)
        for load in loads:
            idx, edge, action = self._ring(load)
            at = action.at
            n = action.order
            if n not in self.orders:
                raise ValueError(f"Include order {n} to represent this load.")
            if n == 1 and (not lateral or (lateral < 2 and not tilt)):
                raise ValueError("Order one ring loads need physical lateral and tilt restraints.")
            if n == 0 and action.cosine[2] and not any(e.circumferential for e in cuts):
                raise ValueError("A torque needs a circumferential support.")
            planar = case.caps and n > 0 and not isinstance(at, Joint)
            held = (
                (edge.axial or planar, edge.radial, edge.circumferential)
                if edge
                else (False, False, False)
            )
            if any(
                h and (c or s) for h, c, s in zip(held, action.cosine, action.sine, strict=True)
            ):
                raise ValueError(f"Load at {at!r} acts on a restrained component or planar cap.")
            position = base._mesh.translations[idx]
            if action.pattern is not None:
                if action.pattern.count % self.repeats:
                    raise ValueError("The selected sector excludes a load harmonic.")
                radius = base._mesh.nodes[idx, 1]
                projection = self.space.load(action.pattern, radius, action.measure)
                force[position] += np.asarray(action.cosine)[:, None] * projection
            elif n == 0:
                force[position, 0] += action.cosine
            else:
                k = 2 * self.orders.index(n) - 1
                # The angular means of cos² and sin² are both one half.
                force[position, k] += 0.5 * np.asarray(action.cosine)
                force[position, k + 1] += 0.5 * np.asarray(action.sine)
        return force.reshape(-1)

    def _assemble(self, q, case, fraction, geometry, layout, applied):
        base = self.base
        projection = self._projection
        band = layout.band
        dt = fraction * case.delta_temperature
        local = layout.expand(q)[band.indices]
        args = base._args(case, fraction)
        if geometry == "linear":
            zero = np.zeros_like(local)
            if self._linear is None:
                self._linear = projection.derivatives(zero, base._args(case, 0.0), 0.0)[1]
            K = self._linear
            F = projection.residual(zero, args, dt) + np.einsum("eij,ej->ei", K, local)
        else:
            joints = base._mesh.joints
            joint = joints.harmonic(local, self._phi, self.space.project) if joints else None
            F, K = projection.derivatives(local if joint is None else joint.local, args, dt)
            if joint is not None:
                F, K = joint.pull(F, K)
        forces, K = layout.reduce(F, K)
        return band.scatter(forces) - fraction * applied, K

    def _solution(self, case, result, geometry, loads, layout, products=0):
        base = self.base
        support = result.constrained.reshape(-1, self.width)
        reactions = 2 * np.pi * np.stack([support[:6], support[-6:]])
        return HarmonicSolution(
            self,
            case,
            loads,
            geometry,
            result.iterations,
            result.residual,
            result.correction,
            result.positive,
            _readonly(reactions),
            base._joint_reactions(support),
            _readonly(layout.expand(result.q)),
            None if result.tangent is None else _readonly(result.tangent),
            products,
        )

    def solve(
        self,
        case: Case,
        *,
        loads: Iterable[RingAction] = (),
        geometry: Literal["linear", "nonlinear"] = "nonlinear",
        steps: int = 1,
        max_iterations: int = 24,
        tolerance: float = 1e-8,
        initial: Solution | HarmonicSolution | None = None,
        solver: Literal["direct", "krylov"] = "direct",
    ) -> HarmonicSolution:
        """Solve simultaneous Fourier equilibrium from zero or a compatible equilibrium.

        Supply the axisymmetric case and reference ring loads. An axisymmetric
        initial solution can seed pressure before applying nonuniform actions.
        A smaller harmonic space on the same base and lands can seed a
        larger one. Newly added orders start at zero.
        The direct solver factors a coupled band. For many harmonics,
        solver="krylov" applies the same tangent without storing order pairs.
        """
        if solver not in ("direct", "krylov"):
            raise ValueError("Choose solver='direct' or 'krylov'.")
        base = self.base
        base._check_case(case)
        if case.delta_temperature and any(b.section.thermal is None for b in self.regions.values()):
            raise ValueError("All land sections need thermal expansion for delta_temperature.")
        loads = tuple(loads)
        if self.enrichment == "auto" and any(getattr(a, "pattern", None) for a in loads):
            union = (*self.pattern_loads, *loads)
            if _angular.edges(base, self.repeats, union) != self.space.knots:
                prepared = base.fourier(
                    orders=self.orders, angles=self.angles, enrichment="auto", loads=union
                )
                return prepared.solve(
                    case,
                    loads=loads,
                    geometry=geometry,
                    steps=steps,
                    max_iterations=max_iterations,
                    tolerance=tolerance,
                    initial=initial,
                    solver=solver,
                )
        applied = self._forces(case, loads)
        layout = self._layout(case)
        band = layout.band
        q0 = None
        if initial is not None:
            if isinstance(initial, Solution) and initial.model._mesh.indices is base._mesh.indices:
                q0 = np.zeros(layout.size)
                q0[:: self.width] = initial._q
            elif (
                isinstance(initial, HarmonicSolution)
                and initial.model.base is base
                and initial.model.regions == self.regions
            ):
                q0 = self.space.transfer(
                    initial.model.space, initial._q.reshape(base._mesh.size, -1)
                ).ravel()
            else:
                raise ValueError("Start from the same meridian preparation and land definitions.")

        system = None
        if solver == "krylov":
            from tensyl.shells.solve._krylov import Krylov

            system = Krylov(self, case, geometry, layout, applied)

        def assemble(q, fraction):
            if system is not None:
                return system.assemble(q, fraction)
            return self._assemble(q, case, fraction, geometry, layout, applied)

        result = iterate(
            assemble,
            case=case,
            geometry=geometry,
            steps=steps,
            max_iterations=max_iterations,
            tolerance=tolerance,
            band=band,
            scale=np.repeat(base._scale, self.width),
            length=base._length,
            load_scale=max(base._load_scale(case), float(np.max(abs(applied)))),
            extension_index=-6 * self.width,
            initial=q0,
            iterative=system is not None,
        )
        return self._solution(
            case, result, geometry, loads, layout, 0 if system is None else system.products
        )

    def trace(
        self,
        increment: Case,
        *,
        preload: Case | None = None,
        loads: Iterable[RingAction] = (),
        preload_loads: Iterable[RingAction] = (),
        step: float = 0.05,
        steps: int = 40,
        min_step: float | None = None,
        displacement_scale: float | None = None,
        tolerance: float = 1.0e-8,
        max_iterations: int = 16,
        stop_after_turns: int | None = None,
    ) -> EquilibriumPath[HarmonicSolution]:
        """Follow a proportional nonlinear equilibrium path through simple folds.

        step bounds the dimensionless distance along the load-displacement
        path. The default displacement scale is the RMS nodal translation
        from the starting tangent at unit increment. Supply a physical
        displacement_scale to fix this norm across meshes. Turning points
        on this branch do not exclude earlier symmetry-breaking modes.
        """
        from tensyl.shells.analysis.continuation import trace

        return trace(
            self,
            increment,
            preload=preload,
            loads=loads,
            preload_loads=preload_loads,
            step=step,
            steps=steps,
            min_step=min_step,
            displacement_scale=displacement_scale,
            tolerance=tolerance,
            max_iterations=max_iterations,
            stop_after_turns=stop_after_turns,
        )

    def buckling(
        self,
        increment: Case,
        *,
        orders: Iterable[int] | None = None,
        accuracy=None,
        loads: Iterable[RingAction] = (),
        preload: Case | None = None,
        preload_loads: Iterable[RingAction] = (),
        angles: int | None = None,
        max_factor: float = 1.0,
        required_factor: float | None = None,
        intervals: int = 8,
        rtol: float = 1.0e-4,
        tolerance: float = 1.0e-10,
        equilibrium_tolerance: float = 1.0e-5,
        solver: Literal["direct", "krylov"] = "direct",
        cyclic: bool = False,
        _audit=None,
    ) -> CoupledBuckling:
        """Find a sampled loss of stiffness under combined axisymmetric and ring loads.

        tolerance is the retained-space Newton tolerance. equilibrium_tolerance
        applies to the additional residual on the wider perturbation space.

        Hold preload and preload_loads fixed. Scale increment and loads
        together. Supply perturbation orders including the equilibrium
        orders. Excess imbalance on that space withholds the factor.
        With cyclic=True, test each phase family independently and give
        angles per equilibrium sector. Each witness stores its own family.
        """
        from tensyl.shells.analysis._coupled_path import scan

        options = dict(
            loads=tuple(loads),
            preload=preload,
            preload_loads=tuple(preload_loads),
            angles=angles,
            max_factor=max_factor,
            intervals=intervals,
            rtol=rtol,
            tolerance=tolerance,
            equilibrium_tolerance=equilibrium_tolerance,
            solver=solver,
            cyclic=cyclic,
        )
        if orders is None:
            from tensyl.shells.analysis._refinement import fixed_path

            return fixed_path(self, increment, accuracy, options, required_factor)
        if accuracy is not None:
            raise ValueError("Choose automatic accuracy or explicit orders.")
        from tensyl.shells.analysis.capability import progress

        progress(required_factor, max_factor)
        return replace(
            scan(self, increment, orders=orders, audit=_audit, **options),
            required_factor=required_factor,
        )
