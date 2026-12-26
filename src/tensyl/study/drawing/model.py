"""Resolve a drawing once, preserving the names on the uncut reference wall."""

from __future__ import annotations

from collections import defaultdict
from functools import cached_property
from types import SimpleNamespace

import numpy as np

from tensyl.shells.drawing.topology import Cavity, orient_cavity

from .mesh import TOL, inside, mesh
from .profiles import Profile


class Model:
    """A resolved SI drawing. Rebuild after editing any source dimension or control."""

    bounds: dict
    nodes: dict[tuple[str, int, int], int]
    theta: np.ndarray
    cell: np.ndarray
    owners: np.ndarray
    u: np.ndarray
    angle: np.ndarray
    area: dict
    cells: list
    edges: dict

    def __init__(self, study):
        self.study = study
        self.identity = study.model_dump_json()
        if not study.parts or any("." in k for k in study.parts):
            raise ValueError("Use part names without dots.")
        self.profiles = {k: Profile(part.surface) for k, part in study.parts.items()}
        self.features = {k: p.stations(study.parts[k].features) for k, p in self.profiles.items()}
        self.rings = {}
        self.radius = {}
        self.attached = {}
        links = defaultdict(list)
        points = {}
        parts = {}
        for k, p in self.profiles.items():
            for side, u in self.features[k].items():
                if "." in side:
                    raise ValueError("Reserve dots for part and station separation.")
                g = p(u)
                points[f"{k}.{side}"] = (float(g.x), float(g.radius))
            v, w = np.polynomial.legendre.leggauss(20)
            volume = 0.0
            for a, b in zip(p.knots[:-1], p.knots[1:], strict=True):
                g = p(a + (b - a) * (v + 1) / 2)
                volume += np.pi * (b - a) / 2 * float(w @ (g.radius**2 * g.x_u))
            parts[k] = SimpleNamespace(volume=volume)
        for name, ring in study.rings.items():
            if name in points or not ring.attachments.keys() <= set(ring.sides):
                raise ValueError(f"Ambiguous ring or unknown attachment at {name}.")
            anchor = ring.sides[0]
            if anchor in ring.attachments:
                raise ValueError("Use the continuous side as the ring reference.")
            for side in ring.sides:
                if side not in points or side in self.attached or not points[side][1]:
                    raise ValueError(f"Unknown, repeated or polar attachment {side}.")
                self.attached[side] = name
                a, k = anchor.split(".")[0], side.split(".")[0]
                dx = points[anchor][0] - points[side][0]
                links[a].append((k, dx))
                links[k].append((a, -dx))
                if ring.smooth:
                    first = self.geometry(anchor)
                    other = self.geometry(side)
                    if not np.allclose(
                        [first.radius, *first.tangent],
                        [other.radius, *other.tangent],
                        rtol=1e-10,
                        atol=1e-12,
                    ):
                        raise ValueError(f"Radius or tangent mismatch at {name}.")
            self.rings[name] = ring.sides
            self.radius[name] = ring.radius or max(points[s][1] for s in ring.sides)
        self.origins = {}
        for root in self.profiles:
            if root in self.origins:
                continue
            self.origins[root] = 0.0
            stack = [root]
            while stack:
                a = stack.pop()
                for k, dx in links[a]:
                    x = self.origins[a] + dx
                    if k not in self.origins:
                        self.origins[k] = x
                        stack.append(k)
                    elif abs(x - self.origins[k]) > TOL:
                        raise ValueError("Inconsistent axial placement.")
        origin = min(self.origins.values())
        self.origins = {k: x - origin for k, x in self.origins.items()}
        self.faces = {}
        self.volumes = {}
        occupied = set()
        for name, sides in study.cavities.items():
            ends = {}
            for k in sides:
                if k not in parts:
                    raise ValueError(f"Open or missing pressure face {k}.")
                for side in ("start", "end"):
                    end = f"{k}.{side}"
                    if not points[end][1]:
                        continue
                    if end not in self.attached:
                        raise ValueError(f"Open cavity at {end}.")
                    ring = self.attached[end]
                    if any(
                        law.kind == "elastic"
                        for law in study.rings[ring].attachments.get(end, {}).values()
                    ):
                        raise ValueError(f"Require a continuously sealed pressure face at {end}.")
                    ends[end] = ring
            f, v = orient_cavity(name, Cavity(*sides), parts, ends, points)
            if occupied.intersection(f.items()):
                raise ValueError("Duplicate pressure face.")
            occupied.update(f.items())
            self.faces[name] = dict(f)
            self.volumes[name] = float(v)
        for k, a in study.actions.items():
            if a.order and a.measure == "total" or (a.phase and not a.order):
                raise ValueError(f"Use intensity for harmonic action {k} and phase with an order.")
        for target in [*study.supports, *(a.at for a in study.actions.values())]:
            if target in study.rings:
                continue
            if target not in points or not points[target][1] or target in self.attached:
                raise ValueError(f"Use a named, nonpolar free station or its ring at {target}.")
            self.rings[target] = [target]
            self.radius[target] = points[target][1]
        for target in study.probes.values():
            if target not in points:
                raise ValueError(f"Unknown probe {target}.")
        if study.actions.keys() & study.surface_loads.keys():
            raise ValueError("Use unique ring and surface action names.")
        if any(a.part not in study.parts for a in study.surface_loads.values()):
            raise ValueError("Unknown surface load owner.")
        for thermal in study.temperatures.values():
            if any(a.part not in study.parts for a in thermal.boundaries.values()):
                raise ValueError("Unknown temperature owner.")
        for name, case in study.cases.items():
            if (
                not case.actions.keys() <= (study.actions.keys() | study.surface_loads.keys())
                or not case.pressures.keys() <= self.faces.keys()
            ):
                raise ValueError(f"Unknown action or cavity in {name}.")
            if case.temperature and case.temperature not in study.temperatures:
                raise ValueError(f"Unknown temperature control in {name}.")
            path = set()
            parent = name
            while parent:
                if parent in path or parent not in study.cases:
                    raise ValueError(f"Cyclic or unknown parent at {parent}.")
                path.add(parent)
                parent = study.cases[parent].parent
        mesh(self)
        self.sides = {}
        for side in points:
            k, feature = side.split(".")
            self.sides[side] = (k, int(np.argmin(abs(self.bounds[k] - self.features[k][feature]))))
        for joint in study.thermal_joints.values():
            a, b = joint.sides
            if a == b or not self.attached.get(a) or self.attached[a] != self.attached.get(b):
                raise ValueError("Connect two different sides of the same thermal joint.")
            self.arc_map(joint.arcs)
        self.wall = np.empty(len(self.cell), object)
        for name, part in study.parts.items():
            mask = self.owners == name
            self.wall[mask] = part.wall
            assigned = np.zeros_like(mask)
            for band in part.bands.values():
                active = (
                    mask
                    & (self.u >= self.position(name, band.start))
                    & (self.u <= self.position(name, band.end))
                    & inside(band, self.angle)
                )
                if np.any(active & assigned):
                    raise ValueError(f"Overlapping bands on {name}.")
                assigned |= active
                self.wall[active] = band.wall
        if not set(self.wall) <= study.walls.keys():
            raise ValueError("Unknown wall.")
        from .sections import Sections

        self.sections = Sections(self)

    def arc_map(self, laws):
        arcs = {}
        for j, t in enumerate((self.theta[1:] + self.theta[:-1]) / 2):
            for label, law in laws.items():
                if not inside(law, t):
                    continue
                if j in arcs:
                    raise ValueError(f"Overlapping arcs at {label}.")
                arcs[j] = (label, law)
        return arcs

    def geometry(self, side):
        k, f = side.split(".")
        return self.profiles[k](self.features[k][f])

    def position(self, part, key):
        u = self.features[part].get(key) if isinstance(key, str) else key
        if u is None or not 0 <= u <= 1:
            raise ValueError(f"Unknown or invalid position {part}.{key}.")
        return u

    def validate(self, *, check_temperatures=True):
        """Check declared temperature fields and report the reference geometry and mass."""
        if self.identity != self.study.model_dump_json():
            raise ValueError("Prepare the modified drawing again.")
        if check_temperatures:
            for name in self.study.temperatures:
                self.temperature(name)
        self.sections.prepare(np.full(len(self.u), self.study.reference_temperature))
        return dict(
            format="tensyl.result/v2",
            id=self.study.id,
            units="SI",
            status="validated",
            input=self.study.model_dump(mode="json", exclude_defaults=True),
            stations={
                k: {
                    n: dict(
                        u=u,
                        x=float(self.profiles[k](u).x) + self.origins[k],
                        distance=self.profiles[k].distance(u),
                    )
                    for n, u in f.items()
                }
                for k, f in self.features.items()
            },
            area=self.area,
            mass=self.sections.mass,
            findings=sorted(self.sections.findings),
            volume=self.volumes,
            cells=len(self.cells),
            jobs={},
        )

    @cached_property
    def thermal_nodes(self):
        """Repeat the seam column for interpolation on the last angular interval."""
        ids = {
            k: np.empty((len(bounds), len(self.theta)), dtype=int)
            for k, bounds in self.bounds.items()
        }
        for (part, i, j), node in self.nodes.items():
            ids[part][i, j] = node
        for grid in ids.values():
            grid[:, -1] = grid[:, 0]
            grid.setflags(write=False)
        return ids

    def temperature(self, name, *, previous=None, fraction=1.0):
        """Resolve a steady surface field from the original drawing at a control fraction."""
        from .thermal import resolve

        return resolve(self, name, previous, fraction)

    def restore(self, data):
        """Reopen a JSON checkpoint for a child of the accepted case."""
        from .history import Checkpoint

        return Checkpoint.restore(self, data)

    def path_derivative(self, name, q, *, fraction, restart=None, spacing=1e-5):
        """Derivative of the nonlinear residual, with the reduced displacement held fixed."""
        from .history import Path

        parent = self.study.cases[name].parent
        if (restart is None and parent is not None) or (
            restart is not None and (restart.identity != self.identity or restart.name != parent)
        ):
            raise ValueError("Supply the accepted parent checkpoint.")
        return Path(self, name, restart).derivative(q, fraction, spacing)

    @cached_property
    def engine(self):
        from .mechanics import Engine

        return Engine(self)

    def solve(self, name, *, restart=None):
        """Follow one named case from its parent or a compatible accepted checkpoint."""
        from .history import solve

        if self.identity != self.study.model_dump_json():
            raise ValueError("Prepare the modified drawing again.")
        return solve(self, name, restart)
