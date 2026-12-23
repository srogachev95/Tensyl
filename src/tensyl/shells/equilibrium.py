"""Axisymmetric equilibrium for a smooth chain of thin elastic shells."""

from __future__ import annotations

from collections.abc import Iterable
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.core._validation import positive_number
from tensyl.shells import _kernel
from tensyl.shells._band import Band, solve
from tensyl.shells._mesh import discretize
from tensyl.shells.assembly import Assembly
from tensyl.shells.loads import Case, ConvergenceError, Edge
from tensyl.shells.solution import Solution
from tensyl.walls.state import _readonly

if TYPE_CHECKING:
    from tensyl.shells.stability import BucklingResult


def _restraints(nodes, start: Edge | None, end: Edge | None):
    fixed = []
    spin = False
    axial = False
    for i, edge, name in [(0, start, "start"), (len(nodes) - 1, end, "end")]:
        base = 6 * i
        if nodes[i, 1] == 0.0:
            if edge is not None:
                raise ValueError(f"The {name} is a pole. Omit the edge restraint there.")
            fixed.extend([base + 2, base + 3, base + 4])
            continue
        if not isinstance(edge, Edge):
            raise ValueError(f"Specify {name}=Edge(...) at the open cut. Edge() is free.")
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
    if not axial:
        fixed.append(0)
    if not spin:
        radius = nodes[:, 1]
        if not np.any(radius > 0):
            raise ValueError("Use at least two elements between poles.")
        fixed.append(6 * int(np.argmax(radius)) + 4)
    return np.array(sorted(fixed), dtype=int)


class PreparedAssembly:
    """Reusable mesh and constraints for an assembly. Build with Assembly.prepare()."""

    def __init__(
        self, assembly: Assembly, *, start: Edge | None, end: Edge | None, quadrature: int
    ):
        self.assembly = assembly
        self.start = start
        self.end = end
        mesh = discretize(assembly, quadrature)
        self._mesh = mesh
        fixed = _restraints(mesh.nodes, start, end)
        self._band = Band(mesh.indices, mesh.size, fixed)
        self._length = max(assembly.length, float(mesh.nodes[:, 1].max()))
        self._scale = np.tile([1.0, self._length], mesh.size // 2)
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

    def _check_case(self, case: Case):
        if not isinstance(case, Case):
            raise TypeError("Supply a Case or use solve_many for an envelope.")
        if case.pressure and not self.assembly.closed and not case.caps:
            raise ValueError("Pressure on an open cut requires caps=True for sealed planar ends.")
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

    def _args(self, case: Case, fraction: float):
        m = self._mesh
        return (
            m.shape,
            m.reference,
            m.weights,
            m.abd,
            m.thermal * (fraction * case.delta_temperature) + m.bay * (fraction * case.pressure),
            np.full(len(m.indices), fraction * case.pressure),
        )

    def _balance(self, local, case, fraction):
        total = self._band.scatter(local)
        total[0] += case.axial_force * fraction / (2 * np.pi)
        total[-6] -= case.axial_force * fraction / (2 * np.pi)
        return total

    def _initial_stiffness(self):
        if self._linear is None:
            m = self._mesh
            _, k = _kernel.derivatives(
                np.zeros_like(m.indices, dtype=float), *self._args(Case(name="reference"), 0.0)
            )
            self._linear = k
        return self._linear

    def solve(
        self,
        case: Case,
        *,
        geometry: Literal["linear", "nonlinear"] = "nonlinear",
        steps: int = 1,
        max_iterations: int = 24,
        tolerance: float = 1.0e-8,
        initial: Solution | None = None,
    ) -> Solution:
        """Solve equilibrium, taking equal load steps from zero if requested.

        A warm start must belong to this prepared assembly. With an initial
        state, solve the new target directly in one step. Convergence requires
        both a scaled force balance and a small displacement correction.
        """
        self._check_case(case)
        if geometry not in ("linear", "nonlinear"):
            raise ValueError("geometry must be 'linear' or 'nonlinear'.")
        for name, value in (("steps", steps), ("max_iterations", max_iterations)):
            if not isinstance(value, int) or isinstance(value, bool) or value < 1:
                raise ValueError(f"{name} must be a positive integer.")
        tolerance = positive_number(tolerance, name="tolerance")
        if tolerance >= 1.0:
            raise ValueError("Use a relative tolerance below 1.")
        if geometry == "linear" and (steps != 1 or initial is not None):
            raise ValueError("A linear solve takes one step from the reference.")
        if initial is not None and (initial.model is not self or steps != 1):
            raise ValueError("Warm starts need the same prepared model and steps=1.")
        m, band = self._mesh, self._band
        q = initial._q.copy() if initial is not None else np.zeros(m.size)
        fixed = band.fixed
        count = 0
        for step in range(1, steps + 1):
            fraction = step / steps
            q[fixed] = 0.0
            if case.extension:
                q[-6] = case.extension * fraction
            args = self._args(case, fraction)
            # A restart may have almost zero initial imbalance. Use the
            # loads themselves for a repeatable relative residual scale.
            radius = float(m.nodes[:, 1].max())
            reference_load = fraction * max(
                abs(case.axial_force) / (2 * np.pi),
                abs(case.pressure) * radius**2,
                abs(case.delta_temperature) * float(np.max(abs(m.thermal[:, :3]))) * radius,
                abs(case.extension) / self.assembly.length * float(m.abd[:, 0, 0].max()) * radius,
            )
            for _ in range(max_iterations):
                count += 1
                if geometry == "linear":
                    # Linearize at the unloaded reference, holding pressure
                    # and thermal loads independent of the displacement.
                    k = self._initial_stiffness()
                    load = _kernel.residual(np.zeros_like(m.indices, dtype=float), *args)
                    local = load + np.einsum("eij,ej->ei", k, q[m.indices])
                else:
                    local, k = _kernel.derivatives(q[m.indices], *args)
                total = self._balance(local, case, fraction)
                K = band.assemble(k)
                if not (np.isfinite(total).all() and np.isfinite(K).all()):
                    raise ConvergenceError(f"{case.name!r} reached a non-finite shell state.")
                residual = total.copy()
                residual[fixed] = 0.0
                force_norm = float(np.max(np.abs(residual / self._scale)))
                if reference_load == 0.0:
                    reference_load = force_norm
                error = force_norm / reference_load if reference_load else force_norm
                try:
                    dq, positive = solve(K, -residual)
                except np.linalg.LinAlgError as exc:
                    raise ConvergenceError(
                        f"{case.name!r} has a singular tangent at step {step}."
                    ) from exc
                if not np.isfinite(dq).all():
                    raise ConvergenceError(f"{case.name!r} produced a non-finite correction.")
                correction = float(np.max(abs(dq * self._scale))) / self._length
                if geometry == "linear":
                    q += dq
                    total += band.scatter(np.einsum("eij,ej->ei", k, dq[m.indices]))
                    residual = total.copy()
                    residual[fixed] = 0.0
                    norm = float(np.max(np.abs(residual / self._scale)))
                    error = norm / reference_load if reference_load else norm
                    correction = 0.0
                    if error > tolerance:
                        raise ConvergenceError(f"{case.name!r} linear residual {error:.3g}.")
                    break
                if error <= tolerance and correction <= tolerance:
                    break
                q += dq
            else:
                raise ConvergenceError(
                    f"{case.name!r} failed at step {step}/{steps} after {max_iterations} "
                    f"iterations, relative residual {error:.3g}, correction {correction:.3g}. "
                    "Check restraints, step size and mesh."
                )
        constrained = np.zeros_like(total)
        constrained[fixed] = total[fixed]
        reactions = 2 * np.pi * constrained.reshape(-1, 6)[[0, -1]]
        return Solution(
            self,
            case,
            geometry,
            count,
            float(error),
            correction,
            positive,
            _readonly(reactions),
            _readonly(q),
            _readonly(K),
        )

    def solve_many(
        self,
        cases: Iterable[Case],
        *,
        geometry: Literal["linear", "nonlinear"] = "nonlinear",
        warm_start: bool = False,
    ) -> dict[str, Solution]:
        """Solve in input order with stable unique case names. Warm starts are opt-in."""
        items = tuple(cases)
        for case in items:
            self._check_case(case)
        if len({c.name for c in items}) != len(items):
            raise ValueError("Case names must be unique within an envelope.")
        if warm_start and geometry != "nonlinear":
            raise ValueError("Only nonlinear cases use warm starts.")
        results = {}
        previous = None
        for case in items:
            result = self.solve(case, geometry=geometry, initial=previous)
            if warm_start:
                previous = result
            results[case.name] = result
        return results

    def buckling(
        self,
        increment: Case,
        *,
        orders: Iterable[int],
        preload: Case | None = None,
        max_factor: float = 1.0,
        intervals: int = 8,
        rtol: float = 1.0e-4,
    ) -> BucklingResult:
        """Bracket a sampled loss of stability on the updated elastic branch.

        Hold preload fixed, then scale the increment from zero through
        max_factor. Test every requested order at each accepted state.
        Refine the first detected positive to nonpositive interval to
        relative width rtol. A coarse load grid can miss a narrow crossing.
        No empirical knockdown or material limit is applied here.
        """
        from tensyl.shells.stability import search

        return search(
            self,
            increment,
            orders=orders,
            preload=preload,
            max_factor=max_factor,
            intervals=intervals,
            rtol=rtol,
        )
