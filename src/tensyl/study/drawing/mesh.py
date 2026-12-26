"""One material domain for shell work, heat flow and recovery."""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations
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


def outline(p, o, at):
    """Draw in meridian distance and arc length at the center circle."""
    if o.kind in ("circle", "curve"):
        if o.center is None:
            raise ValueError("Choose an opening center.")
        u = at(o.center)
        r = float(p(u).radius)
        if o.kind == "circle":
            if not o.radius:
                raise ValueError("Specify a port radius.")
            t = np.arange(o.divisions) * TAU / o.divisions
            x, y = o.radius * np.cos(t), o.radius * np.sin(t)
        else:
            if len(o.points) < 4 or (len(o.points) - 1) % 3 or o.points[0] != o.points[-1]:
                raise ValueError("Close a cubic Bézier loop with 3n+1 points.")
            t = np.linspace(0, 1, o.divisions, endpoint=False)
            s = 1 - t
            basis = np.stack([s**3, 3 * s * s * t, 3 * s * t * t, t**3], axis=1)
            x, y = np.concatenate(
                [basis @ o.points[i : i + 4] for i in range(0, len(o.points) - 1, 3)]
            ).T
        x = x + p.distance(u)
    else:
        if o.start is None or o.end is None:
            raise ValueError("Supply window limits.")
        a, b = at(o.start), at(o.end)
        if a >= b:
            raise ValueError("Reversed opening.")
        if o.kind == "window":
            return np.array([[a, -1], [b, -1], [b, 1], [a, 1]]) * [1, o.span / 2]
        r = float(p((a + b) / 2).radius)
        lo, hi = p.distance(a), p.distance(b)
        h = (hi - lo) / 2
        w = r * o.span / 2
        f = o.radius
        if not f or f > min(h, w):
            raise ValueError("Check the corner radius against the window dimensions.")
        t = np.linspace(0, pi / 2, o.divisions // 4 + 1)
        z = np.concatenate(
            [
                ((h - f) + (w - f) * 1j + f * np.exp(1j * t)) * 1j**k
                if h == w
                else np.sign(np.cos((k + 0.5) * pi / 2)) * (h - f)
                + 1j * np.sign(np.sin((k + 0.5) * pi / 2)) * (w - f)
                + f * np.exp(1j * (t + k * pi / 2))
                for k in range(4)
            ]
        )
        x, y = z.real + (hi + lo) / 2, z.imag
    if r <= 0 or np.ptp(y) >= TAU * r / o.count - TOL:
        raise ValueError("Opening reaches a pole or overlaps a repeat.")

    # A loop crossing an end cuts a rim notch. Intersect it with the host below.
    def station(v):
        if v < 0:
            return v / float(p(0).speed)
        if v > p.length:
            return 1 + (v - p.length) / float(p(1).speed)
        return p.locate(v)

    return np.column_stack(([station(t) for t in x], y / r))


def segments(polygon):
    a = np.asarray(polygon, float)
    a = a[np.linalg.norm(a - np.roll(a, 1, axis=0), axis=1) > TOL]
    if len(a) < 3 or np.min(a[:, 0]) >= 1 or np.max(a[:, 0]) <= 0:
        raise ValueError("Opening misses its host or has zero area.")
    edges = np.stack((a, np.roll(a, -1, axis=0)), axis=1)

    def orient(a, b, c):
        v, w = b - a, c - a
        return v[0] * w[1] - v[1] * w[0]

    for (i, (a, b)), (j, (c, d)) in combinations(enumerate(edges), 2):
        if j == i + 1 or j - i == len(edges) - 1:
            continue
        if np.any(np.maximum(a, b) < np.minimum(c, d)) or np.any(
            np.maximum(c, d) < np.minimum(a, b)
        ):
            continue
        if orient(a, b, c) * orient(a, b, d) <= 0 and orient(c, d, a) * orient(c, d, b) <= 0:
            raise ValueError("Self-intersecting opening.")
    return edges


def cuts_at(loops, u):
    removed = []
    for loop in loops:
        a, b = loop[:, 0], loop[:, 1]
        active = (a[:, 0] > u) != (b[:, 0] > u)
        a, b = a[active], b[active]
        values = np.sort(a[:, 1] + (u - a[:, 0]) * (b[:, 1] - a[:, 1]) / (b[:, 0] - a[:, 0]))
        removed.extend(values.reshape(-1, 2))
    start = 0.0
    for lo, hi in sorted(removed, key=lambda pair: pair[0]):
        if hi <= 0 or lo >= TAU:
            continue
        if lo < start - TOL and start > 0:
            raise ValueError("Overlapping openings.")
        if lo > start + TOL:
            yield start, lo
        start = max(start, hi)
    if start < TAU - TOL:
        yield start, TAU


def mesh(model):
    study = model.study
    patterns = [*study.actions.values()]
    for ring in study.rings.values():
        for arcs in ring.attachments.values():
            patterns.extend(arcs.values())
    for seam in study.thermal_joints.values():
        patterns.extend(seam.arcs.values())
    for thermal in study.temperatures.values():
        patterns.extend(thermal.boundaries.values())
    all_loops = {}
    bounds = {}
    model.outlines = {}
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
        loops = []
        for label, o in part.openings.items():
            poly = outline(profile, o, at)
            left, right = poly[:, 0].min(), poly[:, 0].max()
            points.extend([max(left, 0.0), min(right, 1.0)])
            if o.kind == "window":
                patterns.append(o)
            from .inputs import Sector

            # A circumscribing interval gives the two sides independent support.
            low, high = np.min(poly[:, 1]), np.max(poly[:, 1])
            patterns.append(
                Sector(angle=o.angle + (low + high) / 2, span=high - low, count=o.count)
            )
            for i in range(o.count):
                base = poly + [0, (o.angle + i * TAU / o.count) % TAU]
                model.outlines[f"{name}.{label}.{i}"] = base.tolist()
                for shift in (-TAU, 0, TAU):
                    loop = base + [0, shift]
                    if loop[:, 1].max() > 0 and loop[:, 1].min() < TAU:
                        loops.append(segments(loop))
        all_loops[name] = loops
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
    model.loops = all_loops
    model.nodes = {}
    model.cells = []
    model.points = []
    model.edges = defaultdict(dict)
    g, w = roots_legendre(study.quadrature)
    for name in study.parts:
        us = bounds[name]
        loops = all_loops[name]

        def node(i, j, owner=name):
            key = (owner, i, j % (len(model.theta) - 1))
            return model.nodes.setdefault(key, len(model.nodes))

        # Split the integration rule, keeping the interpolation on the original cell.
        splits = list(us)
        for loop in loops:
            splits.extend(loop[:, 0, 0])
            for (x, y), (z, v) in loop:
                if v != y:
                    for t in model.theta:
                        if min(y, v) < t < max(y, v):
                            splits.append(x + (z - x) * (t - y) / (v - y))
        breaks = unique([s for s in splits if 0 <= s <= 1])
        rules = defaultdict(list)
        for a, b in zip(breaks[:-1], breaks[1:], strict=True):
            i = int(np.searchsorted(us, (a + b) / 2) - 1)
            for u, wu in zip(a + (g + 1) * (b - a) / 2, w * (b - a) / 2, strict=True):
                for lo, hi in cuts_at(loops, u):
                    for j, (c, d) in enumerate(zip(model.theta[:-1], model.theta[1:], strict=True)):
                        lft, rgt = max(c, lo), min(d, hi)
                        if rgt <= lft + TOL:
                            continue
                        for t, wt in zip(
                            lft + (g + 1) * (rgt - lft) / 2, w * (rgt - lft) / 2, strict=True
                        ):
                            rules[i, j].append((u, t, wu * wt))
        for (i, j), q in rules.items():
            k = len(model.cells)
            nodes = [node(i + a, j + b) for a in (0, 1) for b in (0, 1)]
            model.cells.append((name, i, j, nodes))
            model.points.extend((k, *point) for point in q)
            for side in (0, 1):
                u = us[i + side]
                if not loops or any(
                    low <= model.theta[j] + TOL and high >= model.theta[j + 1] - TOL
                    for low, high in cuts_at(loops, np.nextafter(u, us[i + 1 - side]))
                ):
                    model.edges[name, i + side][j] = nodes[side * 2 : side * 2 + 2]
        if not rules:
            raise ValueError(f"No material left on {name}.")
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
