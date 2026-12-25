"""Axisymmetric equilibrium for a smooth chain of thin elastic shells."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from copy import copy
from dataclasses import replace
from types import MappingProxyType
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.shells.analysis.accuracy import Accuracy, automatic
from tensyl.shells.assembly import Assembly
from tensyl.shells.drawing.loads import Case, Edge, Joint
from tensyl.shells.element import _kernel
from tensyl.shells.element._mesh import discretize, section_data
from tensyl.shells.results.solution import Solution
from tensyl.shells.solve._newton import iterate
from tensyl.shells.system._band import Band
from tensyl.walls.section import PreparedSection
from tensyl.walls.state import _readonly

if TYPE_CHECKING:
    from tensyl.shells.analysis.continuation import EquilibriumPath
    from tensyl.shells.analysis.coupled import HarmonicModel, HarmonicSolution
    from tensyl.shells.analysis.designs import DesignSweep
    from tensyl.shells.analysis.stability import BucklingResult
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


class PreparedAssembly:
    """Reusable mesh and constraints for an assembly. Build with Assembly.prepare()."""

    def __init__(
        self,
        assembly: Assembly,
        *,
        start: Edge | None,
        end: Edge | None,
        quadrature: int,
        supports: Mapping[Joint, Edge] | None = None,
    ):
        self.assembly = assembly
        self.start = start
        self.end = end
        mesh = discretize(assembly, quadrature)
        self._mesh = mesh
        if supports is not None and not isinstance(supports, Mapping):
            raise TypeError("Use a mapping of Joint to Edge for interior supports.")
        self.supports: Mapping[Joint, Edge] = MappingProxyType(dict(supports or {}))
        fixed = _restraints(mesh, start, end, self.supports)
        self._band = Band(mesh.indices, mesh.size, fixed)
        self._length = max(assembly.length, float(mesh.nodes[:, 1].max()))
        self._scale = np.full(mesh.size, self._length)
        self._scale[mesh.translations] = 1.0
        self._linear = None

    def __repr__(self) -> str:
        return (
            f"PreparedAssembly(parts={tuple(self.assembly.parts)}, "
            f"elements={len(self._mesh.indices)}, free_dofs={self.free_dofs})"
        )

    @property
    def free_dofs(self) -> int:
        """Number of unconstrained order-zero unknowns, including torsion."""
        return self._mesh.size - len(self._band.fixed)

    def refine(self, factor: int = 2) -> PreparedAssembly:
        """Multiply every meridional element count at fixed drawing, quadrature and cuts."""
        if type(factor) is not int or factor < 2:
            raise ValueError("Use an integer factor of at least 2.")
        return self.remesh(
            elements={key: factor * shell.elements for key, shell in self.assembly.parts.items()}
        )

    def remesh(
        self,
        *,
        elements: Mapping[str, int] | None = None,
        cluster: Mapping[str, Literal["start", "end", "both"] | None] | None = None,
    ) -> PreparedAssembly:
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
        return replace(self.assembly, parts=parts).prepare(
            start=self.start, end=self.end, supports=self.supports, quadrature=self._mesh.quadrature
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

    def designs(self, parts: Mapping[str, Population]) -> DesignSweep:
        """Broadcast design axes across named parts while retaining this meridian."""
        from tensyl.shells.analysis.designs import DesignSweep

        return DesignSweep(self, parts)

    @property
    def dimensions(self) -> dict[str, float]:
        """Continuous section and region dimensions, with finite pad parameters on stages."""
        from tensyl.shells.drawing._drawing import dimensions

        return dimensions(self)

    def resize(self, dimensions: Mapping[str, float]) -> PreparedAssembly:
        """Resize physical stock or pad dimensions at fixed mesh and orders."""
        from tensyl.shells.drawing._drawing import resize

        return resize(self, dimensions)

    def mass_gradient(self) -> dict[str, float]:
        """Reference mass derivative accounting for displaced acreage."""
        from tensyl.shells.drawing._drawing import mass_gradient

        return mass_gradient(self)

    def with_sections(self, sections: Mapping[str, PreparedSection]) -> PreparedAssembly:
        """Return an independent model on the same meridian, restraints and quadrature.

        Only the named sections change. The physical datum remains at the same
        radius. Old stiffnesses, numerical factors and equilibrium seeds never
        carry over. Geometry interpolation and the assembly indices are shared.
        """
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

    def _assemble(self, q, case, fraction, geometry):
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

    def _solution(self, case, result, geometry):
        reactions = 2 * np.pi * np.stack([result.constrained[:6], result.constrained[-6:]])
        return Solution(
            self,
            case,
            geometry,
            result.iterations,
            result.residual,
            result.correction,
            result.positive,
            _readonly(reactions),
            self._joint_reactions(result.constrained),
            _readonly(result.q),
            _readonly(result.tangent),
        )

    def solve(
        self,
        case: Case,
        *,
        geometry: Literal["linear", "nonlinear"] = "nonlinear",
        steps: int = 1,
        max_iterations: int = 24,
        tolerance: float = 1.0e-8,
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

    def fourier(
        self,
        *,
        orders: Iterable[int],
        angles: int | None = None,
        enrichment="off",
        loads=(),
    ) -> HarmonicModel:
        """Retain coupled real cosine and sine pairs and solve on the same mesh.

        Include zero. The angular grid integrates over the smallest repeated
        sector implied by the requested orders. Refine it separately.
        The shell drawing owns replacement regions. Angular work over
        the bands uses separate quadrature.
        """
        from tensyl.shells.analysis.coupled import HarmonicModel

        return HarmonicModel(self, orders, angles, enrichment=enrichment, loads=loads)

    def with_regions(self, regions: Mapping[str, Iterable[Land]]) -> PreparedAssembly:
        """Place new named sections on the drawing without changing the mesh."""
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

    def solve_many(
        self,
        cases: Iterable[Case],
        *,
        geometry: Literal["linear", "nonlinear"] = "nonlinear",
        warm_start: bool = False,
        loads=None,
        accuracy: Accuracy | None = None,
    ) -> dict[str, Solution | HarmonicSolution]:
        """Solve in input order with stable unique case names. Warm starts are opt-in."""
        items = tuple(cases)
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
            if not actions and not self.assembly.patterned and not isinstance(previous, Solution):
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
    ) -> BucklingResult:
        """Bracket a sampled loss of stability on the updated elastic branch.

        Hold preload fixed, then scale the increment from zero through
        max_factor. Test every requested order at each accepted state.
        tolerance controls the equilibrium residual and correction separately
        from the relative load bracket width rtol.
        Refine the first detected positive to nonpositive interval to
        relative width rtol. A coarse load grid can miss a narrow crossing.
        No empirical knockdown or material limit is applied here.
        """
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
