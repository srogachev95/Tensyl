"""One preparation for chains and explicit ring assemblies."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from copy import copy
from dataclasses import replace
from types import MappingProxyType
from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from tensyl.shells.analysis import coupled as harmonics
from tensyl.shells.analysis import stage
from tensyl.shells.analysis.accuracy import Accuracy, automatic
from tensyl.shells.drawing import inputs
from tensyl.shells.drawing.loads import Case, Edge, Joint
from tensyl.shells.element import _kernel
from tensyl.shells.element._mesh import discretize, section_data
from tensyl.shells.solution import Solution
from tensyl.shells.solve._newton import iterate
from tensyl.shells.system._band import Band
from tensyl.walls.section import PreparedSection
from tensyl.walls.state import _readonly

if TYPE_CHECKING:
    from tensyl.shells.analysis.continuation import EquilibriumPath
    from tensyl.shells.assembly import Assembly
    from tensyl.shells.drawing.lands import Land
    from tensyl.walls.population import Population


def _restraints(mesh, start: Edge | None, end: Edge | None, supports):
    nodes = mesh.nodes
    fixed = []
    spin = False
    axial = False
    for i, edge, name in [(0, start, "start"), (len(nodes) - 1, end, "end")]:
        base = 0 if i == 0 else mesh.size - 6
        if nodes[i, 1] == 0.0:
            if edge is not None:
                raise ValueError(f"The {name} is a pole. Omit the edge restraint there.")
            fixed.extend([base + 2, base + 3, base + 4])
            continue
        if not isinstance(edge, Edge):
            raise ValueError(f"Specify {name}=Edge(...) at the open cut. Edge() is free.")
        if mesh.assembly.pressure_offset and not (
            edge.radial and edge.circumferential and edge.rotation
        ):
            raise ValueError(
                f"The offset pressure face needs radial, circumferential and rotation "
                f"restraints at the {name} cut to keep the closure planar."
            )
        for j, active in [
            (0, edge.axial),
            (2, edge.radial),
            (3, edge.rotation),
            (4, edge.circumferential),
        ]:
            if active:
                fixed.append(base + j)
        spin |= edge.circumferential
        axial |= edge.axial
    for at, edge in supports.items():
        if not isinstance(at, Joint) or not isinstance(edge, Edge):
            raise TypeError("Use a mapping of Joint to Edge for interior supports.")
        fixed.extend(at._held(mesh, edge))
        spin |= edge.circumferential
        axial |= edge.axial
    if not axial:
        fixed.append(0)
    if not spin:
        radius = nodes[:, 1]
        if not np.any(radius > 0):
            raise ValueError("Use at least two elements between poles.")
        fixed.append(int(mesh.translations[np.argmax(radius), 2]))
    return np.array(sorted(fixed), dtype=int)


class Model:
    """Reusable mesh, restraints and angular space returned by Assembly.prepare().

    The drawing selects shared nodes or explicit ring coordinates. The
    retained harmonics select the angular approximation independently.
    """

    cavity: str | None = None
    solution_type = Solution
    orders: tuple[int, ...] = (0,)
    width: int = 1
    repeats: int = 1
    space: Any = None
    _base: Model | None = None
    coordinates: Any
    boundary: Any
    layout: Any
    restraint: Any = None
    _projection: Any
    _phi: Any
    regions: Any
    angles: int
    enrichment: str
    pattern_loads: tuple
    quadrature: int

    def __init__(
        self,
        assembly: Assembly,
        supports: Mapping | None = None,
        quadrature: int = 5,
        orders=(0,),
        coordinates=None,
        *,
        start: Edge | None = None,
        end: Edge | None = None,
        enrichment="off",
        loads=(),
        space=None,
    ):
        self.assembly = assembly
        self.quadrature = quadrature
        self.layout = assembly.layout
        self.ring_names = MappingProxyType(inputs.locations(assembly))
        self.start, self.end = start, end
        if self.is_graph:
            if start is not None or end is not None:
                raise ValueError("Use supports keyed by ring or cut name.")
            stage.initialize(
                self,
                assembly,
                supports or {},
                quadrature,
                orders,
                coordinates,
                enrichment=enrichment,
                loads=loads,
                space=space,
            )
            return
        mesh = discretize(assembly, quadrature)
        self._mesh = mesh
        if supports is not None and not isinstance(supports, Mapping):
            raise TypeError("Use a mapping of Joint to Edge for interior supports.")
        self.start, self.end, joints = inputs.restraints(
            supports or {}, self.ring_names, start, end
        )
        self.supports: Mapping[Joint, Edge] = MappingProxyType(joints)
        fixed = _restraints(mesh, self.start, self.end, self.supports)
        self._band = Band(mesh.indices, mesh.size, fixed)
        self._length = max(assembly.length, float(mesh.nodes[:, 1].max()))
        self._scale = np.full(mesh.size, self._length)
        self._scale[mesh.translations] = 1.0
        self._linear = None

    @property
    def is_graph(self) -> bool:
        """Whether the drawing specifies its own ring coordinates."""
        return self.layout is not None

    @property
    def coupled(self) -> bool:
        """Whether a chain has a prescribed, coupled Fourier space."""
        return self._base is not None

    @property
    def base(self) -> Model:
        """The preparation that owns the meridional mesh."""
        return self if self._base is None else self._base

    @property
    def patterned(self) -> bool:
        return self.assembly.patterned or bool(self.is_graph and self.coordinates.pads)

    def __repr__(self) -> str:
        return (
            f"Model(parts={tuple(self.assembly.parts)}, elements={len(self._mesh.indices)}, "
            f"orders={self.orders})"
        )

    @property
    def free_dofs(self) -> int:
        """Number of free coordinates before loading, including torsion."""
        if self.is_graph:
            return self.coordinates.restriction(self.space.constraints, ())[0].shape[1]
        if self.coupled:
            band = self._layout(Case(name="reference")).band
            return band.size - len(band.fixed)
        return self._mesh.size - len(self._band.fixed)

    def _on_base(self, model: Model) -> Model:
        model.ring_names = self.ring_names
        model.cavity = self.cavity
        if not self.coupled:
            return model
        return model.fourier(
            self.orders, angles=self.angles, enrichment=self.enrichment, loads=self.pattern_loads
        )

    def fourier(
        self, orders: Iterable[int], *, angles: int | None = None, enrichment=None, loads=None
    ) -> Model:
        """Fix the angular space. Include zero and retain cosine and sine pairs.

        A chain integrates over the smallest repeating sector. Explicit
        rings set their angular grid from the highest order.
        """
        if self.is_graph:
            if angles is not None:
                raise ValueError("Explicit rings choose angles from the highest order.")
            return stage.fourier(self, orders, enrichment=enrichment, loads=loads)
        model = copy(self.base)
        harmonics.initialize(
            model,
            self.base,
            orders,
            angles,
            enrichment="off" if enrichment is None else enrichment,
            loads=() if loads is None else loads,
        )
        return model

    def refine(self, factor: int = 2) -> Model:
        """Multiply the meridional element counts at fixed drawing and supports."""
        if type(factor) is not int or factor < (1 if self.is_graph else 2):
            raise ValueError("Use an integer factor of at least 2.")
        return self.remesh(
            elements={p: s.elements * factor for p, s in self.assembly.parts.items()}
        )

    def remesh(
        self,
        *,
        elements: Mapping[str, int] | None = None,
        cluster: Mapping[str, Literal["start", "end", "both"] | None] | None = None,
    ) -> Model:
        """Set selected part counts or concentrate nodes at the named ends.

        The part coordinate u, drawing dimensions, supports and quadrature
        stay fixed. Pass None for a part to restore uniform spacing.
        """
        counts = {} if elements is None else elements
        spacing = {} if cluster is None else cluster
        if not isinstance(counts, Mapping) or not isinstance(spacing, Mapping):
            raise TypeError("Use mappings from part names to element counts or clustering.")
        requested = counts.keys() | spacing.keys()
        if not requested or not requested <= self.assembly.parts.keys():
            raise ValueError(f"Specify parts from {tuple(self.assembly.parts)}.")
        parts = {
            key: replace(
                shell,
                elements=counts.get(key, shell.elements),
                cluster=spacing.get(key, shell.cluster),
            )
            for key, shell in self.assembly.parts.items()
        }
        if self.is_graph:
            return self._parts(parts)
        return self._on_base(
            replace(self.assembly, parts=parts).prepare(
                start=self.start,
                end=self.end,
                supports=self.supports,
                quadrature=self._mesh.quadrature,
            )
        )

    @property
    def dimensions(self) -> dict[str, float]:
        """Continuous section and region dimensions, with finite pad parameters on stages."""
        from tensyl.shells.drawing._drawing import dimensions

        return dimensions(self)

    def mass_gradient(self) -> dict[str, float]:
        """Reference mass derivative accounting for displaced acreage."""
        from tensyl.shells.drawing._drawing import mass_gradient

        return mass_gradient(self)

    def resize(self, dimensions: Mapping[str, float]) -> Model:
        """Resize physical stock or pad dimensions at fixed mesh and orders."""
        if self.coupled:
            return self._on_base(self.base.resize(dimensions))
        from tensyl.shells.drawing._drawing import resize

        return resize(self, dimensions)

    def with_sections(self, sections: Mapping[str, PreparedSection]) -> Model:
        """Return an independent model on the same meridian, restraints and quadrature.

        Only the named sections change. The physical datum remains at the same
        radius. Old stiffnesses, numerical factors and equilibrium seeds never
        carry over. Geometry interpolation and the assembly indices are shared.
        """
        if self.is_graph:
            return stage.with_sections(self, sections)
        if self.coupled:
            return self._on_base(self.base.with_sections(sections))
        if not sections:
            raise ValueError("Specify at least one named section to replace.")
        parts = dict(self.assembly.parts)
        for name, section in sections.items():
            if name not in parts:
                raise KeyError(f"Unknown part {name!r}. Choose from {tuple(parts)}.")
            parts[name] = replace(parts[name], section=section)
        assembly = replace(self.assembly, parts=parts)
        abd, thermal, has_thermal = section_data(assembly)
        model = copy(self)
        model.assembly = assembly
        model._mesh = replace(
            self._mesh, assembly=assembly, abd=abd, thermal=thermal, has_thermal=has_thermal
        )
        model._linear = None
        return model

    def with_regions(self, regions: Mapping[str, Iterable[Land]]) -> Model:
        """Place new named sections on the drawing without changing the mesh."""
        if self.is_graph:
            return self._parts(
                {
                    k: replace(p, regions=tuple(regions.get(k, p.regions)))
                    for k, p in self.assembly.parts.items()
                }
            )
        if self.coupled:
            return self._on_base(self.base.with_regions(regions))
        parts = dict(self.assembly.parts)
        for key, items in regions.items():
            parts[key] = replace(parts[key], regions=tuple(items))
        model = copy(self)
        model.assembly = replace(self.assembly, parts=parts)
        model._mesh = replace(
            self._mesh, assembly=model.assembly, has_thermal=section_data(model.assembly)[2]
        )
        model._linear = None
        return model

    def designs(self, parts: Mapping[str, Population]):
        """Broadcast design axes across named parts while retaining this meridian."""
        if self.is_graph:
            from tensyl.shells.analysis._stage_sweep import StageDesigns

            return StageDesigns(self, parts)
        if self.coupled:
            raise ValueError("Prepare design populations before selecting Fourier orders.")
        from tensyl.shells.analysis.designs import DesignSweep

        return DesignSweep(self, parts)

    def extract(self, *parts, state=None, orders=()):
        """Keep an affine support at every cut, frozen at the specified equilibrium."""
        if not self.is_graph:
            raise ValueError("This operation requires explicit rings.")
        from tensyl.shells.analysis._restraint import extract

        return extract(self, *parts, state=state, orders=orders)

    def fixture(self, test, *, preload=None, preload_loads=()):
        """Check test surfaces, thrust, closures, load path and reference radius."""
        if not self.is_graph:
            raise ValueError("This operation requires explicit rings.")
        preload, preload_loads = self.resolve(preload, preload_loads)
        from tensyl.shells.analysis.capability import Path

        orders = set(self.orders) | {getattr(test, "order", 0)}
        model = self if len(orders) == len(self.orders) else self.fourier(sorted(orders))
        return Path(model, test, preload, preload_loads).fixture

    def capability(
        self,
        test,
        *,
        orders=None,
        accuracy=None,
        preload=None,
        preload_loads=(),
        steps=8,
        tolerance=1e-5,
        method="nonlinear",
        continuation=0,
        required=None,
    ):
        """Find a sampled first loss or a signed bound, with optional later steps."""
        if not self.is_graph:
            raise ValueError("This operation requires explicit rings.")
        preload, preload_loads = self.resolve(preload, preload_loads)
        from tensyl.shells.analysis._stage_path import search

        if orders is None:
            from tensyl.shells.analysis._refinement import capability

            return capability(
                self,
                test,
                accuracy,
                dict(
                    preload=preload,
                    preload_loads=preload_loads,
                    steps=steps,
                    tolerance=tolerance,
                    method=method,
                    continuation=continuation,
                    required=required,
                ),
            )
        if accuracy is not None:
            raise ValueError("Choose automatic accuracy or explicit orders.")
        return search(
            self,
            test,
            orders=orders,
            preload=preload,
            preload_loads=preload_loads,
            steps=steps,
            tolerance=tolerance,
            method=method,
            continuation=continuation,
            required=required,
        )

    def _joint_reactions(self, constrained):
        from tensyl.shells.drawing.loads import RingReaction

        out = {}
        for at in self.supports:
            x, r, h = self._mesh.translations[at._node(self._mesh)]
            q = 2 * np.pi * constrained[[x, r, h, r + 1]]
            q.setflags(write=False)
            out[at] = RingReaction(*q)
        return MappingProxyType(out)

    def _check_case(self, case: Case):
        if not isinstance(case, Case):
            raise TypeError("Supply a Case or use solve_many for an envelope.")
        if case.stage_inputs:
            raise ValueError("Use a named ring assembly for stage loads.")
        if (case.pressure or case.pressure_gradient) and not self.assembly.closed and not case.caps:
            raise ValueError("Pressure on an open cut requires caps=True for sealed planar ends.")
        if case.pressure_gradient and not any(
            edge and edge.axial for edge in (self.start, self.end, *self.supports.values())
        ):
            raise ValueError(
                "A pressure gradient needs an explicit axial restraint at a cut or joint."
            )
        if case.caps and self.assembly.closed:
            raise ValueError("Both ends are poles. Do not add caps to a closed shell.")
        if case.delta_temperature and not self._mesh.has_thermal:
            raise ValueError("All sections need thermal expansion for delta_temperature.")
        if case.axial_force or case.extension:
            if self.start is None or self.end is None:
                raise ValueError("Apply axial loading between two open circular ends, not a pole.")
            if self.start.axial and self.end.axial:
                if case.axial_force:
                    raise ValueError("Both ends are held axially. Prescribe extension instead.")
            elif case.extension:
                raise ValueError("Prescribed extension requires axial=True on both ends.")

    def _args(self, case: Case, fraction: float, *, gradient: bool = False):
        m = self._mesh
        if gradient or case.pressure_gradient:
            pressure = np.broadcast_to(
                np.array([case.pressure, case.pressure_gradient]) * fraction, (len(m.indices), 2)
            )
            ref = m.graded_reference
        else:
            pressure = np.full(len(m.indices), fraction * case.pressure)
            ref = m.reference
        return (
            m.shape,
            ref,
            m.weights,
            m.abd,
            m.thermal * (fraction * case.delta_temperature),
            pressure,
        )

    def _balance(self, local, case, fraction):
        total = self._band.scatter(local)
        total[0] += case.axial_force * fraction / (2 * np.pi)
        total[-6] -= case.axial_force * fraction / (2 * np.pi)
        return total

    def _load_scale(self, case: Case):
        # A restart may have almost zero initial imbalance. Scale the
        # relative residual by the target case, independent of the seed.
        m = self._mesh
        radius = float(m.nodes[:, 1].max())
        return max(
            abs(case.axial_force) / (2 * np.pi),
            abs(case.pressure) * radius**2,
            abs(case.pressure + case.pressure_gradient * self.assembly.length) * radius**2,
            abs(case.delta_temperature) * float(np.max(abs(m.thermal[:, :3]))) * radius,
            abs(case.extension) / self.assembly.length * float(m.abd[:, 0, 0].max()) * radius,
        )

    def _initial_stiffness(self):
        if self._linear is None:
            m = self._mesh
            _, k = _kernel.derivatives(
                np.zeros_like(m.indices, dtype=float), *self._args(Case(name="reference"), 0.0)
            )
            self._linear = k
        return self._linear

    def _layout(self, case):
        return harmonics._layout(self, case)

    def _ring(self, load):
        return harmonics._ring(self, load)

    def _forces(self, case, loads):
        return harmonics._forces(self, case, loads)

    def _setup_regions(self):
        return stage._setup_regions(self)

    def _parts(self, parts):
        return stage._parts(self, parts)

    def _actions(self, loads):
        return stage._actions(self, loads)

    def _applied(self, case, loads):
        return stage._applied(self, case, loads)

    def _evaluate(self, q, case, applied, linear=False, *, fill=None, scale=1.0):
        return stage._evaluate(self, q, case, applied, linear, fill=fill, scale=scale)

    def force_scale(self, evaluation, case, fraction, metric):
        return stage.force_scale(self, evaluation, case, fraction, metric)

    def _assemble(self, q, case, fraction, geometry, *args):
        if self.coupled:
            return harmonics._assemble(self, q, case, fraction, geometry, *args)
        m = self._mesh
        args = self._args(case, fraction)
        if geometry == "linear":
            k = self._initial_stiffness()
            load = _kernel.residual(np.zeros_like(m.indices, dtype=float), *args)
            local = load + np.einsum("eij,ej->ei", k, q[m.indices])
        else:
            coords = q[m.indices]
            joint = m.joints.axis(coords) if m.joints else None
            local, k = _kernel.derivatives(coords if joint is None else joint.local, *args)
            if joint is not None:
                local, k = joint.pull(local, k)
        return self._balance(local, case, fraction), k

    def _solution(self, case, result, geometry, *args):
        if self.coupled:
            return harmonics._solution(self, case, result, geometry, *args)
        reactions = 2 * np.pi * np.stack([result.constrained[:6], result.constrained[-6:]])
        return Solution(
            self,
            case,
            (),
            geometry,
            _readonly(result.q),
            result.iterations,
            result.residual,
            result.positive,
            result.correction,
            _readonly(reactions),
            self._joint_reactions(result.constrained),
            _readonly(result.tangent),
        )

    def resolve(self, case: Case | None, loads=()):
        """Resolve case actions at physical rings, preserving each load exactly once."""
        loads = tuple(loads)
        if case is not None:
            if not isinstance(case, Case):
                raise TypeError("Supply a Case or use solve_many for an envelope.")
            if case.loads:
                if loads:
                    raise ValueError("Supply loads on the case or separately, once.")
                loads = case.loads
                case = replace(case, loads=())
            if self.is_graph:
                case = inputs.pressure_case(self.assembly, case)
            elif self.cavity and case.cavities:
                case = inputs.shared_pressure(self.cavity, case)
        if not loads:
            return case, ()
        if self.is_graph:
            return case, tuple(inputs.ring_actions(self.layout, loads))
        return case, tuple(inputs.shared_actions(self.ring_names, self._mesh, loads))

    def solve(
        self,
        case: Case | None = None,
        *,
        geometry: Literal["linear", "nonlinear"] = "nonlinear",
        steps: int = 1,
        max_iterations: int | None = None,
        tolerance: float | None = None,
        solver: Literal["direct", "krylov"] = "direct",
        initial: Solution | None = None,
        loads=(),
        accuracy: Accuracy | None = None,
        probes=None,
        absolute=None,
    ) -> Solution:
        """Solve equilibrium, taking equal load steps from zero if requested.

        A warm start must belong to this prepared assembly. With an initial
        state, solve the new target directly in one step. Convergence requires
        both a scaled force balance and a small displacement correction.
        """
        case, loads = self.resolve(case, loads)
        if solver != "direct" and not self.coupled:
            raise ValueError("Select coupled Fourier orders to use the Krylov solver.")
        if max_iterations is None:
            max_iterations = 35 if self.is_graph else 24
        if tolerance is None:
            tolerance = 1e-9 if self.is_graph else 1e-8
        if self.is_graph:
            return stage.solve(
                self,
                case,
                loads=loads,
                geometry=geometry,
                initial=initial,
                tolerance=tolerance,
                max_iterations=max_iterations,
                steps=steps,
                accuracy=accuracy,
                probes=probes,
                absolute=absolute,
            )
        if case is None:
            case = Case(name="unloaded")
        if self.coupled:
            if accuracy is not None or probes is not None or absolute is not None:
                raise ValueError("Choose automatic accuracy before fixing orders.")
            return harmonics.solve(
                self,
                case,
                loads=loads,
                geometry=geometry,
                initial=initial,
                tolerance=tolerance,
                max_iterations=max_iterations,
                steps=steps,
                solver=solver,
            )
        self._check_case(case)
        loads = tuple(loads)
        if self.assembly.patterned or loads:
            return automatic(
                self,
                case,
                loads,
                accuracy,
                probes=probes,
                absolute=absolute,
                geometry=geometry,
                initial=initial,
                tolerance=tolerance,
                max_iterations=max_iterations,
                steps=steps,
            )
        if initial is not None and (not isinstance(initial, Solution) or initial.model is not self):
            raise ValueError("Warm starts need the same prepared model.")

        def assemble(q, fraction):
            return self._assemble(q, case, fraction, geometry)

        result = iterate(
            assemble,
            case=case,
            geometry=geometry,
            steps=steps,
            max_iterations=max_iterations,
            tolerance=tolerance,
            band=self._band,
            scale=self._scale,
            length=self._length,
            load_scale=self._load_scale(case),
            extension_index=-6,
            initial=None if initial is None else initial._q,
        )
        return self._solution(case, result, geometry)

    def solve_many(
        self,
        cases: Iterable[Case],
        *,
        geometry: Literal["linear", "nonlinear"] = "nonlinear",
        warm_start: bool = False,
        loads=None,
        accuracy: Accuracy | None = None,
    ) -> dict[str, Solution]:
        """Solve in input order with stable unique case names. Warm starts are opt-in."""
        items = tuple(cases)
        if not self.is_graph:
            for case in items:
                self._check_case(case)
        if len({c.name for c in items}) != len(items):
            raise ValueError("Case names must be unique within an envelope.")
        if warm_start and geometry != "nonlinear":
            raise ValueError("Only nonlinear cases use warm starts.")
        loads = loads or {}
        if set(loads) - {c.name for c in items}:
            raise ValueError("Unknown case in loads.")
        results = {}
        previous = None
        for case in items:
            actions = tuple(loads.get(case.name, ()))
            if (
                not actions
                and not self.assembly.patterned
                and previous is not None
                and previous.model is not self
            ):
                previous = None
            result = self.solve(
                case, geometry=geometry, initial=previous, loads=actions, accuracy=accuracy
            )
            if warm_start:
                previous = result
            results[case.name] = result
        return results

    def trace(
        self,
        increment: Case,
        *,
        preload: Case | None = None,
        step: float = 0.05,
        steps: int = 40,
        min_step: float | None = None,
        displacement_scale: float | None = None,
        tolerance: float = 1.0e-8,
        max_iterations: int = 16,
        stop_after_turns: int | None = None,
        loads=(),
        preload_loads=(),
        accuracy=None,
    ) -> EquilibriumPath[Solution]:
        """Follow a proportional nonlinear equilibrium path through simple folds.

        step bounds the dimensionless distance along the load-displacement
        path. The default displacement scale is the RMS nodal translation
        from the starting tangent at unit increment. Supply a physical
        displacement_scale to fix this norm across meshes. Turning points
        on this branch do not exclude earlier symmetry-breaking modes.
        """
        increment, loads = self.resolve(increment, loads)
        preload, preload_loads = self.resolve(preload, preload_loads)
        if self.is_graph:
            raise ValueError("Use capability(..., continuation=...) for explicit rings.")
        if self.coupled:
            if accuracy is not None:
                raise ValueError("Choose automatic accuracy before fixing orders.")
            return harmonics.trace(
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
        from tensyl.shells.analysis._refinement import trace_check

        return trace_check(
            self,
            increment,
            accuracy,
            dict(
                preload=preload,
                loads=tuple(loads),
                preload_loads=tuple(preload_loads),
                step=step,
                steps=steps,
                min_step=min_step,
                displacement_scale=displacement_scale,
                tolerance=tolerance,
                max_iterations=max_iterations,
                stop_after_turns=stop_after_turns,
            ),
        )

    def buckling(
        self,
        increment: Case,
        *,
        orders: Iterable[int] | None = None,
        loads=(),
        preload_loads=(),
        accuracy=None,
        preload: Case | None = None,
        max_factor: float = 1.0,
        required_factor: float | None = None,
        intervals: int = 8,
        rtol: float = 1.0e-4,
        tolerance: float = 1.0e-10,
        angles: int | None = None,
        equilibrium_tolerance: float = 1e-5,
        solver: Literal["direct", "krylov"] = "direct",
        cyclic: bool = False,
        _audit=None,
    ):
        """Bracket a sampled loss of stability on the updated elastic branch.

        Hold preload fixed, then scale the increment from zero through
        max_factor. Test every requested order at each accepted state.
        tolerance controls the equilibrium residual and correction separately
        from the relative load bracket width rtol.
        Refine the first detected positive to nonpositive interval to
        relative width rtol. A coarse load grid can miss a narrow crossing.
        No empirical knockdown or material limit is applied here.
        """
        preload, preload_loads = self.resolve(preload, preload_loads)
        if self.is_graph:
            if solver != "direct" or cyclic or angles is not None or equilibrium_tolerance != 1e-5:
                raise ValueError("Use explicit ring perturbation orders for this drawing.")
            return stage.pressure_test(
                self,
                increment,
                loads,
                preload,
                preload_loads,
                orders,
                accuracy,
                intervals,
                rtol,
                max_factor,
                required_factor,
            )
        increment, loads = self.resolve(increment, loads)
        if self.coupled:
            return harmonics.buckling(
                self,
                increment,
                orders=orders,
                accuracy=accuracy,
                loads=loads,
                preload=preload,
                preload_loads=preload_loads,
                angles=angles,
                max_factor=max_factor,
                required_factor=required_factor,
                intervals=intervals,
                rtol=rtol,
                tolerance=tolerance,
                equilibrium_tolerance=equilibrium_tolerance,
                solver=solver,
                cyclic=cyclic,
                _audit=_audit,
            )
        if cyclic or angles is not None or solver != "direct" or equilibrium_tolerance != 1e-5:
            raise ValueError("Select coupled Fourier orders to set coupled solver options.")
        from tensyl.shells.analysis._refinement import path_check

        return path_check(
            self,
            increment,
            accuracy,
            dict(
                loads=tuple(loads),
                preload_loads=tuple(preload_loads),
                preload=preload,
                max_factor=max_factor,
                intervals=intervals,
                rtol=rtol,
                tolerance=tolerance,
            ),
            orders,
            required_factor,
        )
