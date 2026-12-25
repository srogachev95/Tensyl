"""Nonlinear equilibrium on a graph of Fourier shell spans."""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import gcd
from types import MappingProxyType
from typing import Any

import numpy as np
from scipy.sparse import csc_matrix, diags, kron

from tensyl.shells.analysis.accuracy import Convergence, automatic, symmetry
from tensyl.shells.drawing.loads import Case, ConvergenceError
from tensyl.shells.element import _harmonics, _kernel
from tensyl.shells.results.sampling import FieldQueries
from tensyl.shells.results.solution import ShellState, _strain, station
from tensyl.shells.system import _angular
from tensyl.shells.system._fourier import orders_tuple
from tensyl.shells.system._junction import Coordinates
from tensyl.shells.system._pressure import Boundary, PressureWork
from tensyl.shells.system._projection import Projection
from tensyl.shells.system._spans import Partition, full_solve, reduce_field, scatter, symmetric
from tensyl.walls.state import _readonly


def _waves(orders):
    return np.r_[0, np.repeat(orders[1:], 2)].astype(int)


class PreparedStage:
    """A fixed hardware selection, endpoint map, quadrature and restraint set."""

    def __init__(
        self,
        assembly,
        supports,
        quadrature,
        orders=(0,),
        coordinates=None,
        *,
        enrichment="off",
        loads=(),
        space=None,
    ):
        self.assembly = assembly
        self.restraint = None
        self.layout = assembly.layout
        if not 4 <= quadrature <= 16:
            raise ValueError("Choose 4 to 16 Gauss points.")
        unknown = set(supports) - self.layout.rings.keys()
        missing = set(self.layout.cuts) - supports.keys()
        if unknown or missing:
            raise ValueError(
                f"Check support names. Unknown {sorted(unknown)}, missing {sorted(missing)}."
            )
        self.supports = MappingProxyType(dict(supports))
        self.coordinates = coordinates or Coordinates(assembly, quadrature, supports)
        self._mesh = self.coordinates.mesh
        self.orders = tuple(sorted(orders_tuple(orders)))
        if self.orders[0] != 0:
            raise ValueError("Include order zero in equilibrium.")
        self.enrichment = _angular.policy(enrichment)
        self.pattern_loads = tuple(loads)
        if space is None:
            # Use one periodic sector for identical repeats. Buckling
            # searches include order one and restore the full circumference.
            repeat = 1
            if self.enrichment != "off" and len(self.orders) > 1:
                repeat = gcd(*self.orders, symmetry(self, self.pattern_loads)[0])
            owners = []
            knots = (
                ()
                if self.enrichment == "off" or len(self.orders) == 1
                else _angular.edges(self, repeat, self.pattern_loads, owners=owners)
            )
            angle_count = 8 * (max(self.orders) // repeat) + 1
            space = _angular.Angular(self.orders, repeat, angle_count, knots, owners=owners)
        self.space = space
        self.repeats = space.repeat
        self.phi = space.phi
        self.width = self.phi.shape[-1]
        self._setup_regions()
        self.weights = np.where(_waves(self.space.constraints) == 0, 1.0, 0.5)
        self.spring = kron(self.coordinates.spring, diags(self.weights), format="csc")
        if self.coordinates.pads:
            indices, blocks = [], []
            for ids, radius, law in self.coordinates.pads:
                indices.append((ids[:, None] * self.width + np.arange(self.width)).ravel())
                blocks.append(np.kron(radius * law.stiffness, self.space.gram(law.pattern, radius)))
            self.spring += scatter(
                np.array(indices), np.array(blocks), self.coordinates.size * self.width
            )
        self.indices = (
            self._mesh.indices[:, :, None] * self.width + np.arange(self.width)
        ).reshape(len(self._mesh.indices), -1)
        self.quadrature = quadrature
        self.boundary = Boundary(self)

    @property
    def patterned(self):
        return bool(self.regions or self.coordinates.pads)

    def _setup_regions(self):
        self.regions = self.assembly.region_map
        self._projection = Projection(self._mesh, self.orders, self.phi, space=self.space)

    def extract(self, *parts, state=None, orders=()):
        """Keep an affine support at every cut, frozen at the specified equilibrium."""
        from tensyl.shells.analysis._restraint import extract

        return extract(self, *parts, state=state, orders=orders)

    def fourier(self, orders, *, enrichment=None, loads=None):
        enrichment = self.enrichment if enrichment is None else enrichment
        loads = self.pattern_loads if loads is None else tuple(loads)
        orders = tuple(orders)
        if self.restraint is not None:
            if not set(self.orders) <= set(orders):
                raise ValueError("Keep the installed reference orders during refinement.")
            if (
                tuple(orders) == self.orders
                and enrichment == self.enrichment
                and loads == self.pattern_loads
            ):
                return self
            original = self.restraint.reference
            full = original.model.fourier(
                orders, enrichment=enrichment, loads=(*original.loads, *loads)
            )
            installed = full.solve(original.case, loads=original.loads)
            return full.extract(*self.assembly.parts, state=installed)
        return PreparedStage(
            self.assembly,
            self.supports,
            self.quadrature,
            orders,
            self.coordinates,
            enrichment=enrichment,
            loads=loads,
        )

    def refine(self, factor=2):
        if type(factor) is not int or factor < 1:
            raise ValueError("Use a positive integer refinement factor.")
        return self._parts(
            {p: replace(s, elements=s.elements * factor) for p, s in self.assembly.parts.items()}
        )

    def _parts(self, parts):
        if self.restraint is not None:
            raise ValueError("Rebuild the installed reference before extracting a new design.")
        return PreparedStage(
            replace(self.assembly, parts=parts),
            self.supports,
            self.quadrature,
            self.orders,
            enrichment=self.enrichment,
            loads=self.pattern_loads,
        )

    @property
    def dimensions(self) -> dict[str, float]:
        """Continuous section and region dimensions, with finite pad parameters on stages."""
        from tensyl.shells.drawing._drawing import dimensions

        return dimensions(self)

    def resize(self, dimensions):
        """Resize physical stock or pad dimensions at fixed mesh and orders."""
        from tensyl.shells.drawing._drawing import resize

        return resize(self, dimensions)

    def mass_gradient(self) -> dict[str, float]:
        """Reference mass derivative accounting for displaced acreage."""
        from tensyl.shells.drawing._drawing import mass_gradient

        return mass_gradient(self)

    def with_sections(self, sections):
        if not sections or not sections.keys() <= self.assembly.parts.keys():
            raise ValueError("Replace sections of existing parts.")
        from copy import copy

        from tensyl.shells.element._mesh import section_data

        if self.restraint is not None:
            raise ValueError("Rebuild the installed stage before changing sections.")
        other = copy(self)
        other.assembly = replace(
            self.assembly,
            parts={
                p: replace(s, section=sections[p]) if p in sections else s
                for p, s in self.assembly.parts.items()
            },
        )
        abd, thermal, has_thermal = section_data(other.assembly)
        other.coordinates = copy(self.coordinates)
        other.coordinates.mesh = other._mesh = replace(
            self._mesh, assembly=other.assembly, abd=abd, thermal=thermal, has_thermal=has_thermal
        )
        if other.enrichment != "off" and other.width > 1:
            return other.fourier(other.orders)
        other._setup_regions()
        other.boundary = copy(self.boundary)
        other.boundary.model = other
        other.boundary.caps = dict(self.boundary.caps)
        return other

    def designs(self, parts):
        """Vary sections using broadcast SkinSweep, OrthogridSweep or SectionSweep inputs."""
        from tensyl.shells.analysis._stage_sweep import StageDesigns

        return StageDesigns(self, parts)

    def _actions(self, loads):
        from tensyl.shells.drawing.topology import Action

        f = np.zeros((self.coordinates.size, self.width))
        for a in loads:
            if not isinstance(a, Action) or a.at not in self.layout.rings:
                raise ValueError("Apply an Action at a named ring or cut.")
            if a.order not in self.orders:
                raise ValueError(f"Include equilibrium order {a.order} for {a.at}.")
            ids = self.coordinates.rings[a.at]
            amp = np.array([a.axial, a.radial, a.circumferential, a.rotation])
            radius = self.layout.rings[a.at].radius
            if a.pattern is not None:
                f[ids] += amp[:, None] * self.space.load(a.pattern, radius, a.measure)
                continue
            amp = amp * (radius if a.measure == "per_length" else 1 / (2 * np.pi))
            if a.order == 0:
                f[ids, 0] += amp
            else:
                i = 2 * self.orders.index(a.order) - 1
                f[ids, i] += 0.5 * amp * np.cos(a.phase)
                f[ids, i + 1] += 0.5 * amp * np.sin(a.phase)
        return f

    def _applied(self, case, loads):
        applied = self._actions(
            (*self.restraint.loads, *loads) if self.restraint is not None else loads
        )
        if case.dry_inertia:
            for name, mass in case.masses.items():
                applied[self.coordinates.rings[name][0], 0] -= (
                    mass * case.acceleration / (2 * np.pi)
                )
        return applied

    def fixture(self, test, *, preload=None, preload_loads=()):
        """Check test surfaces, thrust, closures, load path and reference radius."""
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

    def _evaluate(self, q, case, applied, linear=False, *, fill=None, scale=1.0):
        m = self._mesh
        w = self.width
        c = self.coordinates
        # Internal virtual work is per radian. No end is inferred by row number.
        mapping = c.map(q, self.phi, project=self.space.project)
        args = (
            m.shape,
            m.reference,
            m.weights,
            m.abd,
            m.thermal * case.delta_temperature,
            np.zeros(len(m.indices)),
        )
        if w == 1 and not self.regions:
            F, K = _kernel.derivatives(mapping.local[..., 0], *args)
        else:
            F, K = self._projection.derivatives(mapping.local, args, case.delta_temperature)
        size = m.size * w
        raw = np.bincount(self.indices.ravel(), F.ravel(), minlength=size).reshape(-1, w)
        stiffness = scatter(self.indices, K, size)
        if fill is None:
            _, fill = self.boundary.prepare(case)
        work = PressureWork(self.boundary, case, mapping.raw, fill, scale)
        raw -= work.force
        if not linear:
            stiffness = stiffness - work.derivative()
        J = mapping.derivative()
        H = mapping.curvature(raw if not linear else np.zeros_like(raw))
        internal = J.T @ raw.ravel()
        tangent = J.T @ stiffness @ J + mapping.second(H) + self.spring
        if case._balance is not None:
            # Only the pressure increment is balanced. Its current projected
            # area controls a uniform axial action, without tying rim motions.
            ring, parts, delta = case._balance
            from tensyl.shells.system._pressure import cuts

            fixture = Case(
                name="balance",
                increments={p: delta for p in parts},
                ends={k: case.ends[k] for k in cuts(self, set(parts))},
            )
            increment = PressureWork(self.boundary, fixture, mapping.raw, {}, scale)
            j = c.rings[ring][0]
            applied = applied.copy()
            applied[j, 0] -= increment.total
            work.axial["balance." + ring] = -2 * np.pi * increment.total
            if not linear:
                row = increment.derivative()[:: 6 * w].sum(axis=0)
                column = csc_matrix(([1.0], ([j * w], [0])), shape=(q.size, 1))
                tangent = tangent + column @ csc_matrix(row) @ J
        residual = internal + self.spring @ q.ravel() - applied.ravel()
        if self.restraint is not None:
            tangent = tangent + self.restraint.matrix()
            residual = residual + self.restraint.residual(q)
        return Evaluation(mapping, raw, H, tangent.tocsc(), residual, applied, stiffness, work)

    def force_scale(self, evaluation, case, fraction, metric) -> float:
        """Reference actions per radian, independent of the Newton seed and mesh density."""
        m = self._mesh
        radius = float(m.nodes[:, 1].max())
        return max(
            float(np.max(abs(evaluation.applied.ravel() / metric))),
            float(np.max(abs(self.restraint.force.ravel() / metric))) if self.restraint else 0.0,
            fraction * evaluation.work.peak * radius**2,
            fraction * abs(case.delta_temperature) * float(np.max(abs(m.thermal[:, :3]))) * radius,
            float(np.max(abs(evaluation.work.force))),
            1.0e-8,
        )

    def solve(
        self,
        case=None,
        *,
        loads=(),
        geometry="nonlinear",
        initial=None,
        tolerance=1e-9,
        max_iterations=35,
        steps=1,
        accuracy=None,
        probes=None,
        absolute=None,
    ):
        """Select harmonics for angular features or solve on the prescribed basis."""
        loads = tuple(loads)
        variable = self.patterned or any(
            getattr(a, "pattern", None) or getattr(a, "order", 0) for a in loads
        )
        if (
            self.restraint is None
            and self.width > 1
            and self.enrichment == "auto"
            and any(getattr(a, "pattern", None) for a in loads)
        ):
            union = (*self.pattern_loads, *loads)
            if (
                any(a.pattern and a.pattern.count % self.repeats for a in loads)
                or _angular.edges(self, self.repeats, union) != self.space.knots
            ):
                prepared = self.fourier(self.orders, loads=union)
                if initial is not None:
                    initial = replace(
                        initial, model=prepared, q=prepared.space.transfer(self.space, initial.q)
                    )
                return prepared.solve(
                    case,
                    loads=loads,
                    geometry=geometry,
                    steps=steps,
                    max_iterations=max_iterations,
                    tolerance=tolerance,
                    initial=initial,
                )
        if self.restraint is None and self.width == 1 and variable:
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
        if accuracy is not None and (self.width > 1 or self.restraint is not None):
            raise ValueError(
                "Choose automatic accuracy on the installed drawing before fixing orders."
            )
        if self.restraint is not None:
            if steps != 1 or geometry != "nonlinear":
                raise ValueError("Use the frozen equilibrium for a nonlinear one-step restart.")
            case = case or self.restraint.case
            self.restraint.validate(case)
        case = case or Case(name="unloaded")
        if geometry not in ("linear", "nonlinear") or not isinstance(case, Case):
            raise ValueError("Supply a Case and choose linear or nonlinear geometry.")
        if (
            case.pressure
            or case.pressure_gradient
            or case.caps
            or case.axial_force
            or case.extension
        ):
            raise ValueError("Use named faces and Action loads on a stage.")
        if case.delta_temperature and not self._mesh.has_thermal:
            raise ValueError("Every shell must have thermal data.")
        if not np.isfinite(tolerance) or tolerance <= 0 or steps < 1 or max_iterations < 1:
            raise ValueError("Use positive finite solve controls.")
        if initial is not None and initial.model is not self:
            raise ValueError("Restart on the same preparation.")
        loads = tuple(loads)
        planar, fill = self.boundary.prepare(case)
        if 1 in self.orders:
            self.coordinates.check_tilt(planar, loads)
        applied = self._applied(case, loads)
        T, partition = self.coordinates.restriction(self.space.constraints, planar)
        if fill and case.fill_control == "fixed_mass":
            # The free level couples distant shell interiors.
            partition = Partition((np.arange(T.shape[1]),), np.array([], int))
        if not T.shape[1]:
            raise ValueError("No free coordinates.")
        x = np.zeros(T.shape[1])
        if self.restraint is not None:
            x = reduce_field(T, self.restraint.q.ravel())
        if initial is not None and geometry != "linear":
            x = reduce_field(T, initial.q.ravel())

        def evaluate(y, scale):
            q = np.asarray(T @ y).reshape(-1, self.width)
            e = self._evaluate(
                q,
                replace(case, delta_temperature=scale * case.delta_temperature),
                applied * scale,
                geometry == "linear",
                fill=fill,
                scale=scale,
            )
            return e, T.T @ e.residual

        metric = self.coordinates.metric(self.width)
        # Pole ties identify coordinates with the same dimensions.
        units = 1 / np.asarray(abs(T).T @ metric).ravel()
        iterations = 0
        for scale in np.linspace(1 / steps, 1.0, steps):
            e, r = evaluate(x, scale)
            norm = self.force_scale(e, case, scale, metric)
            # The conjugate forces on narrow curvature functions scale
            # with their stiffness. Equilibrate rows by the initial
            # tangent diagonal for a consistent norm during line search.
            d = np.sqrt(abs((T.T @ e.tangent @ T).diagonal()))
            merit = 1 / np.where(d > 0, d, 1.0)
            # Compare a stiff row to the median stiffness in length
            # coordinates. A very short span amplifies cancellation in
            # bending as h**-3. Never amplify a soft or vanishing pivot.
            translations = d[units == 1.0]
            typical = np.median(translations) if translations.size else 0.0
            row_scale = np.minimum(units, typical * merit) if typical else units
            # Limit the reduction to one decade so the physical balance
            # remains within the banded solver's default tolerance.
            row_scale = np.maximum(row_scale, units / 10)
            if self.space.knots:
                row_scale = merit
                norm = max(
                    np.linalg.norm(row_scale * r),
                    np.linalg.norm(row_scale * (T.T @ e.applied.ravel())),
                    np.linalg.norm(d * x),
                    np.finfo(float).tiny,
                )
            for _ in range(max_iterations):
                K = (T.T @ e.tangent @ T).tocsc()
                error = float(np.linalg.norm(row_scale * r, ord=np.inf) / norm)
                if error == 0.0 and geometry != "linear":
                    break
                try:
                    # benchmarks/stage.py: sparse LU beats per-span slicing at 40–320 elements.
                    update = full_solve(K, -r) if K.shape[0] <= 2048 else partition.solve(K, -r)
                except np.linalg.LinAlgError as exc:
                    raise ConvergenceError("Singular stage. Check supports and releases.") from exc
                if (
                    geometry != "linear"
                    and error <= tolerance
                    and np.max(abs(update / units)) <= tolerance * self.assembly.length
                ):
                    break
                iterations += 1
                if geometry == "linear":
                    x = update
                    r = r + K @ x
                    break
                for alpha in 0.5 ** np.arange(14):
                    trial = x + alpha * update
                    new, rr = evaluate(trial, scale)
                    if np.linalg.norm(merit * rr) < np.linalg.norm(merit * r):
                        e, r, x = new, rr, trial
                        break
                else:
                    raise ConvergenceError(
                        f"Stage line search stalled at relative residual {error:.3g}. "
                        "Check restraints, load increment and shortest elements."
                    )
            else:
                raise ConvergenceError("Stage iteration limit reached.")
        q = (T @ x).reshape(-1, self.width)
        if geometry == "linear":
            J = e.mapping.derivative()
            raw = (J @ q.ravel()).reshape(-1, self.width)
            e.mapping.raw = raw
            e.mapping.local = raw[self._mesh.indices]
            e.residual += e.tangent @ q.ravel()
            e.raw += (e.physical @ raw.ravel()).reshape(raw.shape)
        error = float(np.linalg.norm(row_scale * r, ord=np.inf) / norm)
        if not np.isfinite(error) or error > tolerance:
            raise ConvergenceError(f"Stage relative residual {error:.3g} exceeds tolerance.")
        # A frame choice must never provide a reaction. Restore its test
        # equations, including the dependent hoop displacement at a pole.
        if any(self.coordinates.gauges(n, planar) for n in self.orders):
            U, _ = self.coordinates.restriction(self.space.constraints, planar, gauges=False)
            free = (U.T @ e.residual) / (abs(U).T @ metric)
            omitted = np.flatnonzero((abs(T).sum(axis=1).A1 == 0) & (abs(U).sum(axis=1).A1 > 0))
            checks = U[omitted].nonzero()[1]
            if np.max(abs(free[checks])) > 1e-8 * self.force_scale(e, case, 1, metric):
                raise ValueError(
                    "Unbalanced load on a free rigid motion. Supply a physical support."
                )
        stable = partition.positive(K) if symmetric(K) else None
        return StageSolution(
            self,
            case,
            loads,
            geometry,
            q,
            e,
            iterations,
            error,
            stable,
        )


@dataclass
class Evaluation:
    mapping: Any
    raw: np.ndarray
    curvature: np.ndarray
    tangent: Any
    residual: np.ndarray
    applied: np.ndarray
    physical: Any
    work: Any


@dataclass(eq=False)
class StageSolution(FieldQueries):
    """A single equilibrium. Angle coordinates are in radians."""

    model: Any
    case: Case
    loads: tuple
    geometry: str
    q: np.ndarray
    evaluation: Evaluation
    iterations: int
    residual: float
    positive_definite: bool | None
    convergence: Convergence | None = None

    def _local(self):
        local = self.evaluation.mapping.local
        return local[..., 0] if self.model.width == 1 else local

    def at(self, part, *, u, theta=0.0, side="right", region=None):
        from tensyl.shells.drawing.lands import section_at

        coordinates, angles = np.broadcast_arrays(np.asarray(u, float), np.asarray(theta, float))
        coords, pos, shell, ref, shape, elements = station(
            self.model, part, u=coordinates, side=side
        )
        section, region = section_at(shell, shell.regions, coords, pos.radius, angles, region)
        t = (
            _angular.side_angles(shell.regions, pos.radius, angles, region)
            if self.model.space.knots
            else angles
        )
        q = self.evaluation.mapping.local[elements]
        v = np.einsum("aijk,akm->aijm", shape[:, 0], q)
        if self.model.width == 1:
            eta = _strain(v[..., 0], ref[:, 0], self.geometry == "linear")
            disp = v[:, 0, :, 0]
        else:
            if np.any(ref[:, 0, 0] == 0):
                raise ValueError("Sample coupled strains away from the exact pole.")
            eta, f = _harmonics.response(v, ref[:, 0], self.model.space, t.ravel(), self.geometry)
            disp = f[:, 0]
        eta = eta.reshape(coords.shape + (6,))
        sec = section.evaluate(
            strain=eta[..., :3],
            curvature=eta[..., 3:],
            delta_temperature=self.case.delta_temperature,
        )
        return ShellState(
            sec.section,
            sec.strain,
            sec.curvature,
            sec.membrane_force,
            sec.moment,
            sec.delta_temperature,
            part,
            _readonly(coords),
            _readonly(pos.x),
            _readonly(pos.radius),
            _readonly(disp.reshape(coords.shape + (3,))),
            _readonly(angles),
            _readonly(
                self.evaluation.work.at(
                    part,
                    pos.x,
                    pos.x
                    if self.geometry == "linear"
                    else pos.x + disp[:, 0].reshape(coords.shape),
                )["total"]
            ),
            region,
        )

    def pickup(self, part, *, u, side="right", by_land=False, quadrature=0):
        """Integrate axial line forces across the land and adjacent panel."""
        from tensyl.shells.results.pickup import pickup

        return pickup(self, part, u, side, by_land, quadrature)

    def pressure(self, part, *, u, theta=0.0):
        """Resolved side pressures, test increment and signed differential."""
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
        return angular + tuple(
            f"unassigned_gap:{p}:{q}:{a}:{b}" for p, q, (a, b) in self.model.boundary.gaps
        )

    @property
    def liquids(self):
        return self.evaluation.work.liquids

    def volume_change(self, cavity=None):
        """Change in a named cavity on the deformed stage."""
        if cavity not in self.model.layout.volumes:
            raise ValueError("Supply the cavity name.")
        return (
            self.model.boundary.volume(cavity, self.evaluation.mapping.raw)
            - self.model.layout.volumes[cavity]
        )

    def first_moment_change(self):
        raise NotImplementedError("Use the resolved stage pressure forces for the named cavities.")

    def linear_buckling(self, *args, **kwargs):
        raise ValueError("Use model.capability(test, method='linear', preload=case, orders=...).")

    def linearize(self, probes, *, wrt=None, method="auto", step=1.0e-5):
        """Direct equilibrium sensitivities at fixed harmonics and fixed probe stations.

        The relative step controls centered perturbations of assembly work.
        Use the installed model. Independently recheck harmonic resolution
        after a design change.
        """
        from tensyl.shells.analysis._stage_gradient import linearize

        if method not in ("auto", "direct"):
            raise ValueError("Use direct sensitivity solves for a stage.")
        return linearize(self, probes, wrt, step)

    def stability(self, *, orders=None, accuracy=None):
        """Screen the nonlinear tangent, re-equilibrating any new coupled orders."""
        from tensyl.shells.analysis._spectrum import screen

        return screen(self, orders, accuracy)

    def joints(self, *, angles=None):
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
        return Connection(self, name)


class Connection:
    """Signed loads exerted by each branch on the common ring, per reference length."""

    def __init__(self, state, name):
        self.state = state
        c = state.model.coordinates
        e = state.evaluation
        w = state.model.width
        ring = state.model.layout.rings[name]
        self.radius = ring.radius
        self.name = name
        self.ends = ring.ends
        J = e.mapping.derivative()
        self.ids = ids = c.rings[name]
        self.force = {}
        self.relative = {}
        for end in ring.ends:
            i = c.names.index((name, end))
            rows = (c.ends[i, :, None] * w + np.arange(w)).ravel()
            total = -(J[rows].T @ e.raw[c.ends[i]].ravel()).reshape(-1, w)[ids]
            self.force[end] = total / state.model.weights
            self.relative[end] = state.q[c.rows[i, 4:8]]
        self.applied = e.applied[ids] / state.model.weights
        support = state.model.supports.get(name)
        self.reaction = np.zeros_like(self.applied)
        if support is not None:
            residual = e.residual.reshape(-1, w)[ids] / state.model.weights
            held = np.isin(ids, c.fixed)
            self.reaction[held] = residual[held]
            self.reaction -= (state.model.spring @ state.q.ravel()).reshape(-1, w)[
                ids
            ] / state.model.weights

        if state.case.ends.get(name) == "closed" and w > 1:
            self.reaction[0, 1:] = e.residual.reshape(-1, w)[ids[0], 1:] / state.model.weights[1:]
        if state.model.restraint is not None:
            self.reaction -= (
                state.model.restraint.residual(state.q).reshape(-1, w)[ids] / state.model.weights
            )

    def resultant(self):
        """Cartesian forces and moments on the undeformed ring, about its center.

        The reference position is (0,R cos θ,R sin θ). Components of the
        generalized rotation action follow the positive hoop tangent.
        """
        import polars as pl

        rows = []
        R = self.radius
        for end, f in self.force.items():
            C, S = f[:, 1:3].T if 1 in self.state.model.orders else np.zeros((2, 4))
            rows.append(
                dict(
                    end=end,
                    fx=2 * np.pi * f[0, 0],
                    fy=np.pi * (C[1] - S[2]),
                    fz=np.pi * (S[1] + C[2]),
                    mx=2 * np.pi * R * f[2, 0],
                    my=np.pi * (R * S[0] - S[3]),
                    mz=np.pi * (-R * C[0] + C[3]),
                )
            )
        return pl.DataFrame(rows)

    def totals(self):
        """Order-zero cylindrical actions. Components are integrated in the local basis."""
        import polars as pl

        return pl.DataFrame(
            [
                dict(
                    end=k,
                    axial=f[0, 0] * 2 * np.pi,
                    radial=f[1, 0] * 2 * np.pi,
                    circumferential=f[2, 0] * 2 * np.pi,
                    rotation=f[3, 0] * 2 * np.pi,
                )
                for k, f in self.force.items()
            ]
        )

    def at(self, *, theta):
        """Sample forces, moment per length and relative motion on each branch."""
        import polars as pl

        t = np.atleast_1d(np.asarray(theta, float)).ravel()
        if not np.isfinite(t).all():
            raise ValueError("Supply finite angles in radians.")
        a = self.state.model.space.at(t)[:, 0]
        rows = []
        for end in self.ends:
            values = np.column_stack(
                (a @ self.force[end].T / self.radius, a @ self.relative[end].T)
            )
            keys = (
                "axial",
                "radial",
                "circumferential",
                "moment",
                "slip_axial",
                "slip_radial",
                "slip_circumferential",
                "rotation",
            )
            data = {"end": [end] * len(t), "theta": t, **dict(zip(keys, values.T, strict=True))}
            ring = self.state.model.layout.rings[self.name]
            if any(law.pattern is not None or law.arcs for law in ring.attachments.values()):
                law = ring.attachments.get(end)
                traction = values[:, :4].copy()
                active = np.ones(len(t), bool)
                if law and (law.pattern is not None or law.arcs):
                    finite = ~law.rigid
                    active[:] = False
                    traction[:, finite] = 0
                    for _, local in law.intervals(self.radius):
                        mask = local.pattern.contains(self.radius, t) & ~active
                        physical = values[:, 4:] @ local.stiffness.T
                        traction[np.ix_(mask, finite)] = physical[np.ix_(mask, finite)]
                        active |= mask
                data.update(
                    on_pad=active,
                    **{"traction_" + k: v for k, v in zip(keys[:4], traction.T, strict=True)},
                )
            rows.append(pl.DataFrame(data))
        return pl.concat(rows)

    def pads(self):
        """Integrated loads on finite attachment directions about the ring center.

        Return one row per physical attachment pad. Rigid directions
        are continuous and are excluded from the pad law. Use totals()
        for all branch actions including continuous restraints.
        """
        import polars as pl

        ring = self.state.model.layout.rings[self.name]
        rows = []
        space = self.state.model.space
        intervals = (
            (end, label, local)
            for end, law in ring.attachments.items()
            for label, local in law.intervals(self.radius)
        )
        for end, label, law in intervals:
            pattern = law.pattern
            if pattern is None:
                continue
            # Arc length belongs to the common ring. Relative translations
            # act at the attached end, so use its radius for the arm.
            arm = self.state.model.layout.points[end][1]
            for i in range(pattern.count):
                center = pattern.angle + i * pattern.period
                a, w = space.arc(
                    replace(pattern, count=1, angle=center), self.radius, individual=True
                )
                weight = w * self.radius * 2 * np.pi
                slip = space.at(a)[:, 0] @ self.relative[end].T
                x, r, h, m = (slip @ law.stiffness.T).T
                c, s = np.cos(a), np.sin(a)
                rows.append(
                    dict(
                        end=end,
                        arc=label,
                        pad=i,
                        theta=center,
                        axial=weight @ x,
                        radial=weight @ r,
                        circumferential=weight @ h,
                        rotation=weight @ m,
                        fx=weight @ x,
                        fy=weight @ (r * c - h * s),
                        fz=weight @ (r * s + h * c),
                        mx=arm * (weight @ h),
                        my=weight @ ((arm * x - m) * s),
                        mz=weight @ ((m - arm * x) * c),
                    )
                )
        return pl.DataFrame(rows)

    def balance(self):
        """Residual per radian in the retained real harmonic basis, four rows by width."""
        return sum(self.force.values()) + self.applied + self.reaction
