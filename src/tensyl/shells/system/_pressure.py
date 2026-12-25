"""Consistent pressure force, moving free surface and dry body loading.

Per-radian integrals use the actual face normal and current area. The moving
surface follows implicit differentiation of constant clipped volume. See the
stage handbook for sign conventions, data and independent force checks.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csc_matrix

from tensyl.shells.drawing.fluids import Fill, InventoryError, Pressure, Profile
from tensyl.shells.system._face import Surface
from tensyl.shells.system._spans import scatter


def prescribed(data):
    if isinstance(data, Pressure):
        return data
    if isinstance(data, Profile):
        return Pressure(profile=data)
    return Pressure(pressure=float(data))


def cuts(model, parts):
    """Exposed pressure cuts on the selected scope, including isolated rings."""
    return {
        name
        for name in model.layout.cuts
        if model.layout.rings[name].ends[0].split(".")[0] in parts
    }


@dataclass(frozen=True)
class Liquid:
    level: float | None
    volume: float
    capacity: float
    density: float

    @property
    def mass(self):
        return self.volume * self.density


class Boundary:
    """Reference traces reused across equilibrium states and harmonic orders."""

    def __init__(self, model):
        self.model = model
        self.surfaces = {p: Surface(model, p) for p in model.assembly.parts}
        self.faces = {}
        self.gaps = []
        # Distinct offsets spanning the same two rings can trap a volume
        # between two seals. Mechanical constraints do not establish pressure.
        from itertools import combinations

        graph = model.layout
        for p, q in combinations(model.assembly.parts, 2):
            a = tuple(graph.ends.get(p + "." + side) for side in ("start", "end"))
            b = tuple(graph.ends.get(q + "." + side) for side in ("start", "end"))
            if a != b or None in a:
                continue
            radii = [
                graph.points[p + "." + k][1] - graph.points[q + "." + k][1]
                for k in ("start", "end")
            ]
            if not all(radii):
                continue
            seals = {k for v in model.assembly.cavities.values() for k in v.seals}
            if set(a) <= seals and not any(p in f and q in f for f in graph.faces.values()):
                self.gaps.append((p, q, a))
        self.caps = {}
        for name, signs in model.layout.faces.items():
            items = [(self.surfaces[p], s) for p, s in signs.items()]
            # Continue each oriented contour across the gap at a seal. When
            # the faces are coincident this has zero area, even after motion.
            for ring in model.layout.rings.values():
                meet = {}
                for end in ring.ends:
                    part, side = end.rsplit(".", 1)
                    if part in signs:
                        meet[signs[part] * (1 if side == "end" else -1)] = end
                if len(meet) == 2:
                    left, right = meet[1], meet[-1]
                    if (
                        model.layout.points[left][1] != model.layout.points[right][1]
                        or left in ring.attachments
                        or right in ring.attachments
                    ):
                        items.append((Surface(model, pair=(left, right)), 1))
            self.faces[name] = items

    def check(self, case):
        graph = self.model.layout
        missing = set(case.cavities) - graph.faces.keys()
        if missing:
            raise ValueError(f"Unknown cavities {missing}.")
        targets = case.walls.keys() | case.increments.keys()
        if not targets <= self.surfaces.keys():
            raise ValueError("Unknown pressure target.")
        required = cuts(self.model, targets)
        if set(case.ends) != required or not set(case.ends.values()) <= {"wall_only", "closed"}:
            raise ValueError(f"Set ends to wall_only or closed for exactly {sorted(required)}.")
        for name, choice in case.ends.items():
            if choice == "closed" and name not in self.caps:
                ring = graph.rings[name]
                end = ring.ends[0]
                if ring.radius != graph.points[end][1] or end in ring.attachments:
                    raise ValueError("A planar virtual closure needs a direct rim attachment.")
                self.caps[name] = Surface(self.model, pair=(end, end), disk=True)
        if not case.masses.keys() <= graph.rings.keys():
            raise ValueError("Unknown attached mass ring.")
        if case.dry_inertia and self.model.assembly.mass is None:
            missing = [p for p, s in self.model.assembly.parts.items() if s.mass is None]
            raise ValueError(f"Missing dry areal mass on {missing}.")
        return tuple(n for n, v in case.ends.items() if v == "closed")

    def prepare(self, case):
        planar = self.check(case)
        fill = {}
        for name, fluid in case.cavities.items():
            if not isinstance(fluid, Fill):
                continue
            volume = fluid.inventory(self.model.layout.volumes[name])
            capacity = self.model.layout.volumes[name]
            if volume >= capacity:
                raise InventoryError(f"{name}: inventory reaches capacity. Prescribe pressure.")
            h = None
            if volume and case.acceleration and case.fill_control == "fixed_level":
                h = self.level(
                    name,
                    np.zeros((self.model._mesh.size, self.model.width)),
                    volume,
                    np.sign(case.acceleration),
                )
            fill[name] = (volume, h)
        return planar, fill

    def volume(self, name, raw, level=None, direction=1):
        total = 0.0
        for surface, sign in self.faces[name]:
            for phi, weight in zip(self.model.phi, self.model.space.weights, strict=True):
                rule = surface.split(raw, phi, level=level, direction=direction)
                if rule is not None:
                    total += weight * sign * rule.volume(raw, phi)
        return total * 2 * np.pi

    def level(self, name, raw, volume, direction):
        coords = np.concatenate(
            [s.stations(raw, p) for s, _ in self.faces[name] for p in self.model.phi]
        )

        def f(x):
            return self.volume(name, raw, x, direction) - volume

        a, b = float(coords.min()), float(coords.max())
        if f(a) * f(b) > 0:
            raise InventoryError(f"{name}: liquid inventory exceeds current capacity.")
        return brentq(f, a, b, xtol=max(1.0e-15, 1.0e-13 * (b - a)))


class PressureWork:
    """Linearization of one face load state in physical nodal coordinates."""

    def __init__(self, boundary, case, raw, fill, scale=1.0):
        self.boundary = boundary
        model = boundary.model
        self.case = case
        self.raw = raw
        self.scale = scale
        self.peak = 0.0
        self.force = np.zeros_like(raw)
        self.liquids = {}
        self.axial = {}
        self.thrust = {}
        self.inertia = {}
        self._ids = []
        self._blocks = []
        self._angular = []
        self._samples = []
        self.updates = []
        for name, fluid in case.cavities.items():
            if isinstance(fluid, Fill):
                base = Pressure(pressure=fluid.ullage_pressure - case.ambient_pressure)
            else:
                base = prescribed(fluid)
            before = self.total
            for s, sign in boundary.faces[name]:
                if s.name not in case.walls:
                    self._add(
                        s,
                        sign,
                        base,
                        ambient=0 if isinstance(fluid, Fill) else case.ambient_pressure,
                    )
            if isinstance(fluid, Fill):
                self._fill(name, fluid, *fill[name])
            self.axial[name] = (self.total - before) * 2 * np.pi
        for key in sorted(case.walls.keys() | case.increments.keys()):
            before = self.total
            pressure = prescribed(case.walls.get(key, 0.0))
            increment = case.increments.get(key, 0.0)
            self._add(boundary.surfaces[key], 1, pressure, ambient=-increment)
            for name in cuts(model, {key}):
                if case.ends[name] == "closed":
                    end = model.layout.rings[name].ends[0]
                    # The disk runs axis to rim, so its natural normal points aft.
                    sign = -1 if end.endswith(".end") else 1
                    pre_cap = self.total
                    self._add(boundary.caps[name], sign, pressure, ambient=-increment)
                    self.thrust[name] = (self.total - pre_cap) * 2 * np.pi * scale
            self.axial["wall." + key] = (self.total - before) * 2 * np.pi
        if case.dry_inertia:
            m = model._mesh
            for part, span in m.spans.items():
                mass = model.assembly.parts[part].section.areal_mass
                body = (
                    -mass
                    * case.acceleration
                    * np.einsum("eq,eqi->ei", m.weights[span], m.shape[span, :, 0, 0])
                )
                np.add.at(self.force[:, 0], m.indices[span], body)
                self.inertia["shell." + part] = -case.acceleration * model.assembly.parts[part].mass
            model._projection.inertia(m, self.force, case.acceleration)
            self.inertia.update(
                {"equipment." + k: -case.acceleration * v for k, v in case.masses.items()}
            )
        self.force *= scale

    @property
    def total(self):
        return float(self.force[::6, 0].sum())

    def _fill(self, name, fluid, target, h):
        a = self.case.acceleration
        capacity = self.boundary.volume(name, self.raw)
        if capacity <= 0:
            raise InventoryError(f"{name}: nonpositive deformed volume.")
        if target >= capacity and (not a or self.case.fill_control == "fixed_mass"):
            raise InventoryError(f"{name}: lost ullage space.")
        if target and a:
            if h is None:
                h = self.boundary.level(name, self.raw, target, np.sign(a))
            wet = self.boundary.volume(name, self.raw, h, np.sign(a))
            if wet >= capacity * (1 - 1e-13) or wet <= 0:
                raise InventoryError(f"{name}: free surface outside cavity.")
            # p = rho*a*(h-x) over the wet region. It vanishes at the
            # moving waterline, so the boundary term in d(force) is zero.
            row = np.zeros_like(self.raw)
            excluded = np.zeros_like(self.raw)
            area = 0.0
            pressure = Pressure(pressure=0.0, reference=h, gradient=-a * fluid.density)
            for surface, sign in self.boundary.faces[name]:
                # An overridden wall continues to displace liquid. It receives
                # only the specified differential, including in the tangent.
                skip = surface.name in self.case.walls
                area += self._add(
                    surface,
                    sign,
                    pressure,
                    level=h,
                    direction=np.sign(a),
                    row=excluded if skip else row,
                    skip=skip,
                )
            if self.case.fill_control == "fixed_mass":
                if abs(area) <= 1e-14:
                    raise InventoryError(f"{name}: vanishing free surface.")
                # Divergence theorem: wetted axial area = -dV/dh.
                self.updates.append(
                    (fluid.density * a / area, row.ravel(), (row + excluded).ravel())
                )
        else:
            wet = target
        self.liquids[name] = Liquid(h, wet, capacity, fluid.density)

    def _add(self, s, sign, p, *, ambient=0.0, level=None, direction=1, row=None, skip=False):
        model = self.boundary.model
        w = model.width
        profile = p.profile or p.head
        breaks = profile.stations if isinstance(profile, Profile) else ()

        def load(x, x0):
            pressure = p.at(x, x0) - ambient
            if not skip:
                self.peak = max(self.peak, float(np.max(np.abs(pressure), initial=0.0)))
            return pressure, p.gradient

        area = 0.0
        for i, phi in enumerate(model.phi):
            strip = s.split(self.raw, phi, level=level, direction=direction, breaks=breaks)
            if strip is None:
                continue
            f, k, g, u, aa = strip.integrate(self.raw, phi, load, sign * model.space.weights[i])
            area += aa
            if row is not None:
                np.add.at(row, strip.ids, u[..., None] * phi[0])
            if skip:
                continue
            np.add.at(self.force, strip.ids, f[..., None] * phi[0])
            self._ids.append(strip.ids)
            self._blocks.append(k)
            self._angular.append(g)
            if w > 1:
                self._samples.append(np.full(len(k), i))
        return area

    def _project(self, ids, k):
        """Sum physical face terms before expanding the Fourier test and trial bases.

        A seam, a change in wet length or two sides of a common head can
        give different numbers of strips at each angle. Group on all
        twelve physical indices, including duplicated ends on virtual caps.
        This keeps one dense harmonic block per element in the sparse scatter.
        """
        phi = self.boundary.model.phi
        w = phi.shape[-1]
        unique, rows = np.unique(ids, axis=0, return_inverse=True)
        samples = np.concatenate(self._samples)
        shape = (len(unique), 2, len(phi), 12, 12)
        terms = np.zeros(shape)
        for j, data in enumerate((k, np.concatenate(self._angular))):
            np.add.at(terms[:, j], (rows.ravel(), samples), data)
        # dF/dq = k ⊗ (φ φᵀ) + g ⊗ (φ φ′ᵀ). Each physical
        # contribution already includes its angular quadrature weight.
        weights = np.einsum("na,njb->jnab", phi[:, 0], phi[:, :2])
        blocks = terms.reshape(len(unique), -1, 144).transpose(0, 2, 1) @ weights.reshape(
            2 * len(phi), w * w
        )
        blocks = blocks.reshape(-1, 12, 12, w, w).transpose(0, 1, 3, 2, 4)
        indices = unique[:, :, None] * w + np.arange(w)
        return indices.reshape(-1, 12 * w), blocks.reshape(-1, 12 * w, 12 * w)

    def derivative(self, n=0):
        size = self.raw.size
        if not self._ids:
            return csc_matrix((size, size))
        ids = np.concatenate(self._ids)
        k = np.concatenate(self._blocks)
        if self._samples:
            if n:
                raise ValueError("A coupled pressure tangent already includes both phases.")
            ids, k = self._project(ids, k)
        elif n:
            k = k + 1j * n * np.concatenate(self._angular)
        A = scatter(ids, k, size)
        if not n:
            for factor, row, volume in self.updates:
                g = csc_matrix(row[None, :])
                A = A + factor * (g.T @ csc_matrix(volume[None, :]))
        return self.scale * A

    def at(self, part, x0, x):
        """Face pressures in the case datum and signed net pressure on the shell."""
        case = self.case
        values = {}
        sources = {}
        total = np.zeros_like(x, dtype=float)
        for name, fluid in case.cavities.items():
            sign = self.boundary.model.layout.faces[name].get(part)
            if not sign:
                continue
            if isinstance(fluid, Fill):
                h = self.liquids[name].level
                head = (
                    0 if h is None else fluid.density * np.maximum(0.0, case.acceleration * (h - x))
                )
                p = fluid.ullage_pressure + head
                sources[name] = dict(
                    sign=sign, ullage=fluid.ullage_pressure, head=head, source="inventory"
                )
            else:
                data = prescribed(fluid)
                p = data.at(x, x0)
                sources[name] = dict(
                    sign=sign,
                    source="prescribed",
                    base=data.pressure,
                    head=p - data.pressure if data.profile is None else None,
                )
            values[name] = np.broadcast_to(p, total.shape)
            total += sign * (p - case.ambient_pressure)
        if part in case.walls:
            total = np.broadcast_to(prescribed(case.walls[part]).at(x, x0), total.shape)
        increase = case.increments.get(part, 0.0)
        return {
            "faces": values,
            "sources": sources,
            "ambient": case.ambient_pressure,
            "override": part in case.walls,
            "increment": increase,
            "total": total + increase,
        }
