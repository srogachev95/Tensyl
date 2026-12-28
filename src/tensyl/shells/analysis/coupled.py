"""Nonlinear equilibrium of a small set of coupled circumferential harmonics."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import replace
from math import gcd
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.shells.analysis.capability import progress
from tensyl.shells.analysis.continuation import trace as trace_path
from tensyl.shells.analysis.coupled_path import scan
from tensyl.shells.analysis.refinement import fixed_path
from tensyl.shells.drawing.loads import Case, Joint, RingAction
from tensyl.shells.solve.krylov import Krylov
from tensyl.shells.solve.newton import iterate
from tensyl.shells.system import action, angular, families
from tensyl.shells.system.band import Band
from tensyl.shells.system.compact import Fit
from tensyl.shells.system.fourier import orders_tuple
from tensyl.shells.system.projection import Projection
from tensyl.wall.state import _readonly

AngularCache = angular.AngularCache

if TYPE_CHECKING:
    from tensyl.shells.analysis.continuation import EquilibriumPath
    from tensyl.shells.analysis.coupled_path import CoupledBuckling
    from tensyl.shells.drawing.loads import Joint
    from tensyl.shells.model import Model
    from tensyl.shells.solution import Solution


class _Layout:
    """Node-major harmonic blocks. Ties at poles relate sine and cosine terms."""

    def __init__(self, model: Model, case: Case, space):
        m = model._mesh
        self.width = width = space.width
        self.metric = None
        self.size = m.size * width
        fixed, self.ties = families.constraints(model, case, space)
        indices = (width * m.indices[:, :, None] + np.arange(width)).reshape(len(m.indices), -1)
        storage = families.StripBand if space.released else Band
        self.band = storage(indices, self.size, fixed)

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


def initialize(
    self,
    base: Model,
    orders: Iterable[int],
    angles: int | None,
    *,
    enrichment="off",
    loads=(),
):
    self._base = base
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
    self.enrichment = enrichment if isinstance(enrichment, Fit) else angular.policy(enrichment)
    self.pattern_loads = tuple(loads)
    owners = []
    knots = (
        ()
        if self.enrichment == "off"
        else angular.edges(base, self.repeats, self.pattern_loads, owners=owners)
    )
    intervals = (
        enrichment.intervals(base, self.repeats, owners) if isinstance(enrichment, Fit) else ()
    )
    space = angular.space(
        self.orders, self.repeats, angles, knots, owners=owners, intervals=intervals
    )
    bind_space(self, base, space)


def bind_space(self, base, space):
    """Use the same projection and constraints for any prescribed angular field."""
    self._base = base
    self.space = space
    self.orders, self.repeats = space.orders, space.repeat
    self.angles, self.width = space.minimum, space.width
    self._phi = space.phi
    self.regions = base.assembly.region_map
    for (name, label), band in self.regions.items():
        if f"{name}.{label}" in base.assembly.parts:
            raise ValueError(f"Part name {name}.{label} conflicts with a region.")
        if band.count % self.repeats:
            raise ValueError(f"Part {name!r} does not repeat on the selected angular sector.")
    self.mass = base.assembly.mass
    self._projection = Projection(base._mesh, self.orders, self._phi, space=self.space)
    self._layouts = {}
    self._linear = None


def _layout(self, case):
    key = (case.caps, bool(case.axial_force))
    if key not in self._layouts:
        self._layouts[key] = _Layout(self.base, case, self.space)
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
        if n == 0 and action.cosine[0] and not any(e.axial for e in cuts):
            raise ValueError("An axial ring load needs a physical axial support.")
        if n == 0 and action.cosine[2] and not any(e.circumferential for e in cuts):
            raise ValueError("A torque needs a circumferential support.")
        planar = case.caps and n > 0 and not isinstance(at, Joint)
        held = (
            (edge.axial or planar, edge.radial, edge.circumferential)
            if edge
            else (False, False, False)
        )
        if any(h and (c or s) for h, c, s in zip(held, action.cosine, action.sine, strict=True)):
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
            reference = base._args(case, 0.0)
            self._linear = (
                action.linear_elements(projection, reference)
                if projection.fixed_partition
                else projection.derivatives(zero, reference, 0.0)[1]
            )
        K = self._linear
        F = projection.initial_force(args, dt, zero) + np.einsum("eij,ej->ei", K, local)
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
    return self.solution_type(
        self,
        case,
        loads,
        geometry,
        _readonly(layout.expand(result.q)),
        result.iterations,
        result.residual,
        result.positive,
        result.correction,
        _readonly(reactions),
        base._joint_reactions(support),
        None if result.tangent is None else _readonly(result.tangent),
        products=products,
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
    initial: Solution | None = None,
    solver: Literal["direct", "krylov"] = "direct",
) -> Solution:
    """Solve simultaneous Fourier equilibrium from zero or a compatible equilibrium.

    Supply the axisymmetric case and reference ring loads. An axisymmetric
    initial solution can seed pressure before applying nonuniform actions.
    A smaller harmonic space on the same base and lands can seed a
    larger one. Newly added orders start at zero.
    The direct solver factors a coupled band. For many harmonics,
    solver="krylov" applies the same tangent without storing order pairs.
    """
    if self.space.released and geometry != "linear":
        raise ValueError("Independent in-plane slopes require linear geometry.")
    if solver not in ("direct", "krylov"):
        raise ValueError("Choose solver='direct' or 'krylov'.")
    base = self.base
    base._check_case(case)
    if case.delta_temperature and any(b.wall.thermal is None for b in self.regions.values()):
        raise ValueError("All land sections need thermal expansion for delta_temperature.")
    loads = tuple(loads)
    if self.enrichment == "auto" and any(getattr(a, "pattern", None) for a in loads):
        union = (*self.pattern_loads, *loads)
        if angular.edges(base, self.repeats, union) != self.space.knots:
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
        if (
            isinstance(initial, self.solution_type)
            and not initial.model.coupled
            and not initial.model.is_graph
            and initial.model._mesh.indices is base._mesh.indices
        ):
            q0 = np.zeros(layout.size)
            q0[:: self.width] = initial._q
        elif (
            isinstance(initial, self.solution_type)
            and initial.model.coupled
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
) -> EquilibriumPath[Solution]:
    """Follow a proportional nonlinear equilibrium path through simple folds.

    step bounds the dimensionless distance along the load-displacement
    path. The default displacement scale is the RMS nodal translation
    from the starting tangent at unit increment. Supply a physical
    displacement_scale to fix this norm across meshes. Turning points
    on this branch do not exclude earlier symmetry-breaking modes.
    """
    if self.space.released:
        raise ValueError("Independent in-plane slopes require linear geometry.")
    return trace_path(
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
    if self.space.released:
        raise ValueError("Independent in-plane slopes require linear geometry.")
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
        return fixed_path(self, increment, accuracy, options, required_factor)
    if accuracy is not None:
        raise ValueError("Choose automatic accuracy or explicit orders.")
    progress(required_factor, max_factor)
    return replace(
        scan(self, increment, orders=orders, audit=_audit, **options),
        required_factor=required_factor,
    )
