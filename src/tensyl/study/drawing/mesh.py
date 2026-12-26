"""One material domain for shell work, heat flow and recovery."""

from __future__ import annotations

from collections import defaultdict
from math import ceil, pi

import numpy as np
from scipy.special import roots_legendre

TAU = 2 * pi
TOL = 1e-12


def intervals(s):
    for i in range(s.count):
        c = s.angle + i * TAU / s.count
        yield c - s.span / 2, c + s.span / 2


def inside(s, theta):
    period = TAU / s.count
    return abs((theta - s.angle + period / 2) % period - period / 2) <= s.span / 2 + TOL


def unique(values):
    v = np.sort(values)
    return v[np.r_[True, np.diff(v) > TOL]]


def sectors(patterns, n, levels):
    cuts = [0.0, TAU]
    for p in patterns:
        if p.span < TAU:
            cuts.extend(x % TAU for pair in intervals(p) for x in pair)
    stops = unique(cuts)
    stops[0], stops[-1] = 0.0, TAU
    # Leave at least one independent interior node in a gap, even at coarse resolution.
    pts = []
    for a, b in zip(stops[:-1], stops[1:], strict=True):
        m = max(2, ceil(n * (b - a) / TAU - 1e-10))
        pts.extend(np.linspace(a, b, m, endpoint=False))
    base = unique([*pts, TAU])
    edges = (
        unique([x % TAU for p in patterns if p.span < TAU for pair in intervals(p) for x in pair])
        if any(p.span < TAU for p in patterns)
        else []
    )
    for x in edges:
        j = int(np.argmin(abs(base - x)))
        for d in (
            base[j + 1] - x if j < len(base) - 1 else base[1],
            base[j - 1] - x if j else base[-2] - TAU,
        ):
            pts.extend((x + d * 2.0 ** (-i)) % TAU for i in range(1, levels + 1))
    return unique([*pts, TAU])


def mesh(model):
    study = model.study
    patterns = [*study.actions.values()]
    for seam in study.thermal_joints.values():
        patterns.extend(seam.arcs.values())
    for thermal in study.temperatures.values():
        patterns.extend(thermal.boundaries.values())
    bounds = {}
    for name, part in study.parts.items():
        profile = model.profiles[name]

        def at(key, owner=name):
            return model.position(owner, key)

        patterns.extend(part.bands.values())
        points = [*profile.knots, *model.features[name].values()]
        for band in part.bands.values():
            a, b = at(band.start), at(band.end)
            if b <= a:
                raise ValueError("Reversed wall band.")
            points.extend((a, b))
        for th in study.temperatures.values():
            for bc in th.boundaries.values():
                if bc.part == name:
                    points.extend([at(bc.start), at(bc.end)])
                    if isinstance(bc.value, list):
                        points.extend(x for x, _ in bc.value if at(bc.start) < x < at(bc.end))
        for label in [part.wall, *(b.wall for b in part.bands.values())]:
            if label not in study.walls:
                raise ValueError(f"Unknown wall {label}.")
            wall = study.walls[label]
            if not hasattr(wall, "layers"):
                continue
            for v in wall.dimensions(radius=1.0):
                if isinstance(v, list):
                    points.extend(x for x, _ in v if 0 < x < 1)
        knots = unique(points)
        bounds[name] = unique(
            [
                v
                for a, b in zip(knots[:-1], knots[1:], strict=True)
                for v in np.linspace(a, b, 1 + max(1, ceil((b - a) * part.elements - 1e-10)))
            ]
        )
        for side in ("start", "end"):
            if f"{name}.{side}" in model.attached:
                origin, other = (0, 1) if side == "start" else (-1, -2)
                v = bounds[name]
                bounds[name] = unique(
                    [
                        *v,
                        *(
                            v[origin] + (v[other] - v[origin]) * 2.0 ** (-i)
                            for i in range(1, study.edge_levels + 1)
                        ),
                    ]
                )
    model.theta = sectors(patterns, study.angles, study.edge_levels)
    model.bounds = bounds
    model.nodes = {}
    model.cells = []
    model.points = []
    model.edges = defaultdict(dict)
    g, w = roots_legendre(study.quadrature)
    for name in study.parts:
        us = bounds[name]

        def node(i, j, owner=name):
            key = (owner, i, j % (len(model.theta) - 1))
            return model.nodes.setdefault(key, len(model.nodes))

        for i, (a, b) in enumerate(zip(us[:-1], us[1:], strict=True)):
            for j, (c, d) in enumerate(zip(model.theta[:-1], model.theta[1:], strict=True)):
                k = len(model.cells)
                nodes = [node(i + s, j + t) for s in (0, 1) for t in (0, 1)]
                model.cells.append((name, i, j, nodes))
                model.edges[name, i][j] = nodes[:2]
                model.edges[name, i + 1][j] = nodes[2:]
                for u, wu in zip(a + (g + 1) * (b - a) / 2, w * (b - a) / 2, strict=True):
                    for t, wt in zip(c + (g + 1) * (d - c) / 2, w * (d - c) / 2, strict=True):
                        model.points.append((k, u, t, wu * wt))
    model.connectivity = np.array([v[3] for v in model.cells])
    data = np.array(model.points)
    model.cell = data[:, 0].astype(int)
    model.u, model.angle, model.weight = data[:, 1:].T
    model.owners = np.array([c[0] for c in model.cells])[model.cell]
    model.reference = np.empty((len(data), 4))
    model.area = {}
    for owner, p in model.profiles.items():
        mask = model.owners == owner
        v = p(model.u[mask])
        model.reference[mask] = np.column_stack((v.radius, v.tangent, v.curvature[:, 0]))
        model.weight[mask] *= v.radius * v.speed
        model.area[owner] = float(model.weight[mask].sum())
