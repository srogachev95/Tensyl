"""Steady conduction on the undeformed surface. Positive heat enters the wall."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve
from scipy.spatial import QhullError

from .mesh import TAU, TOL, inside
from .sections import interpolate


@dataclass(frozen=True)
class TemperatureField:
    """Nodal and integration point temperatures in kelvin, coverage and heat reactions.

    Heat reactions in watts follow the independent thermal coordinates after
    merging perfect contacts. Positive heat flows into the structure.
    """

    nodal: np.ndarray
    values: np.ndarray
    coverage: np.ndarray
    heat: np.ndarray
    iterations: int
    _bounds: dict = field(repr=False)
    _theta: np.ndarray = field(repr=False)
    _nodes: dict = field(repr=False)

    def at(self, part, *, u, theta=0.0):
        """Interpolate kelvin on the named surface, with angle in radians."""
        if part not in self._bounds:
            raise ValueError(f"Unknown temperature surface {part}.")
        u, angle = np.broadcast_arrays(np.asarray(u, float), np.asarray(theta, float))
        if not np.all((u >= 0) & (u <= 1) & np.isfinite(angle)):
            raise ValueError("Use 0 <= u <= 1 and a finite angle.")
        bounds = self._bounds[part]
        angle = angle % TAU
        i = np.clip(np.searchsorted(bounds, u, side="right") - 1, 0, len(bounds) - 2)
        j = np.minimum(np.searchsorted(self._theta, angle, side="right") - 1, len(self._theta) - 2)
        x = (u - bounds[i]) / (bounds[i + 1] - bounds[i])
        y = (angle - self._theta[j]) / (self._theta[j + 1] - self._theta[j])
        nodes = self._nodes[part]
        a = self.nodal[nodes[i, j]]
        b = self.nodal[nodes[i, j + 1]]
        c = self.nodal[nodes[i + 1, j]]
        d = self.nodal[nodes[i + 1, j + 1]]
        return a + (1 - x) * y * (b - a) + x * (1 - y) * (c - a) + x * y * (d - a)

    def report(self):
        return dict(
            minimum=float(self.nodal.min()),
            maximum=float(self.nodal.max()),
            heat_balance=float(self.heat.sum()),
            iterations=self.iterations,
            coverage={k: int(np.sum(self.coverage == k)) for k in np.unique(self.coverage)},
        )


def _xyz(model, bc, u, t):
    part = bc.part
    p = model.profiles[part]
    values = {}
    for x, y, z, v in bc.xyzt:
        if bc.frame == "assembly":
            x -= model.origins[part]
        a = p.locate(float(np.clip(x, 0, p(1.0).x)), "x")
        g = p(a)
        if np.hypot(x - g.x, np.hypot(y, z) - g.radius) > bc.tolerance:
            raise ValueError(f"Observation off reference datum on {part}.")
        phase = 0.0 if g.radius < TOL else np.arctan2(z, y) % TAU
        if abs(phase - TAU) < TOL:
            phase = 0.0
        key = (round(a, 12), round(float(phase), 12))
        if key in values and values[key] != v:
            raise ValueError("Conflicting pole or seam values.")
        values[key] = v
    if len(values) < 3:
        raise ValueError("Specify the support of a temperature patch with a map.")
    points = []
    for (a, phase), v in values.items():
        if p(a).radius < TOL:
            points.extend((a, h, v) for h in np.unique(t))
        else:
            phase = (phase - bc.angle + np.pi) % TAU - np.pi + bc.angle
            for offset in (-TAU, 0, TAU) if bc.span == TAU else (0,):
                points.append((a, phase + offset, v))
    x, y, v = np.array(points).T
    try:
        result = LinearNDInterpolator(np.column_stack([x, y]), v)(
            u, (t - bc.angle + np.pi) % TAU - np.pi + bc.angle
        )
    except QhullError as exc:
        raise ValueError("Temperature observations do not span a patch.") from exc
    if not np.isfinite(result).all():
        raise ValueError("Incomplete XYZ coverage on the declared support.")
    return result


def prescribed(model, name):
    study = model.study
    n = len(model.nodes)
    fields = np.full(n, np.nan)
    labels = np.full(n, "missing", dtype="<U16")
    if name is None:
        fields[:] = study.reference_temperature
        labels[:] = "reference"
        return fields, labels, False
    th = study.temperatures[name]
    owners = np.array([v[0] for v in model.nodes])
    u = np.array([model.bounds[k][i] for k, i, _ in model.nodes])
    t = np.array([model.theta[j] for _, _, j in model.nodes])
    for bc in th.boundaries.values():
        if bc.part not in study.parts:
            raise ValueError("Unknown temperature owner.")
        a, b = model.position(bc.part, bc.start), model.position(bc.part, bc.end)
        if a > b:
            raise ValueError("Reversed temperature boundary.")
        mask = (owners == bc.part) & (u >= a - TOL) & (u <= b + TOL) & inside(bc, t)
        if mask.sum() < 2 or (a == b and model.profiles[bc.part](a).radius < TOL):
            raise ValueError("Give prescribed temperatures a curve or patch of positive extent.")
        v = _xyz(model, bc, u[mask], t[mask]) if bc.xyzt else interpolate(bc.value, u[mask])
        v = v + {"K": 0.0, "degC": 273.15, "delta_K": study.reference_temperature}[bc.unit]
        if np.any(v <= 0) or np.any(abs(fields[mask] - v) > 1e-8):
            raise ValueError("Conflicting or nonpositive absolute temperatures.")
        fields[mask] = v
        labels[mask] = "interpolated" if bc.xyzt or isinstance(bc.value, list) else "prescribed"
    return fields, labels, th.conduct


def shape(model):
    cells = model.cells
    h = model.theta
    bounds = model.bounds
    a, b, c, d = np.array(
        [(bounds[k][i], bounds[k][i + 1], h[j], h[j + 1]) for k, i, j, _ in cells]
    )[model.cell].T
    x = (model.u - a) / (b - a)
    y = (model.angle - c) / (d - c)
    speed = np.empty_like(x)
    for name, p in model.profiles.items():
        sel = model.owners == name
        speed[sel] = p(model.u[sel]).speed
    N = np.column_stack(((1 - x) * (1 - y), (1 - x) * y, x * (1 - y), x * y))
    ds = np.column_stack((y - 1, -y, 1 - y, y)) / ((b - a) * speed)[:, None]
    dh = -np.column_stack((x - 1, 1 - x, -x, x)) / ((d - c) * model.reference[:, 0])[:, None]
    return N, np.stack((ds, dh), axis=1)


def resolve(m, name, previous=None, fraction=1.0):
    if not 0 <= fraction <= 1:
        raise ValueError("Temperature fraction outside [0,1].")
    known, labels, conduct = prescribed(m, name)
    if fraction < 1:
        start, _, prior_conduct = prescribed(m, previous)
        if name is None:
            known[~np.isfinite(start)] = np.nan
            conduct = prior_conduct
        elif previous is None:
            start[~np.isfinite(known)] = np.nan
        if not np.array_equal(np.isnan(known), np.isnan(start)):
            raise ValueError("Keep thermal boundary support fixed during a ramp.")
        known = start + fraction * (known - start)
    N, B = shape(m)
    local = m.connectivity[m.cell]

    def transfer(values):
        base = values[local[:, 0]]
        return base + np.einsum("pi,pi->p", N, values[local] - base[:, None])

    def result(values, heat, iterations):
        return TemperatureField(
            values, transfer(values), labels, heat, iterations, m.bounds, m.theta, m.thermal_nodes
        )

    n = len(known)
    parent = np.arange(n)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(a, b):
        parent[find(a)] = find(b)

    poles = {}
    for (k, i, _), node in m.nodes.items():
        if m.profiles[k](m.bounds[k][i]).radius == 0:
            union(node, poles.setdefault((k, i), node))
    joints = []
    seen = set()
    for seam in m.study.thermal_joints.values():
        a, b = seam.sides
        for j, (_, arc) in m.arc_map(seam.arcs).items():
            key = (frozenset(seam.sides), j)
            if key in seen:
                raise ValueError("Duplicate thermal path.")
            seen.add(key)
            one, two = (m.edges[m.sides[s]][j] for s in (a, b))
            if arc.conductance == "perfect":
                for x, y in zip(one, two, strict=True):
                    union(x, y)
            elif arc.conductance:
                length = m.radius[m.attached[a]] * (m.theta[j + 1] - m.theta[j])
                K = arc.conductance * length * np.array([[2.0, 1.0], [1.0, 2.0]]) / 6
                joints.append((one + two, np.block([[K, -K], [-K, K]])))
    _, ids = np.unique([find(i) for i in range(n)], return_inverse=True)
    fixed = np.full(ids.max() + 1, np.nan)
    for node, v in enumerate(known):
        if np.isfinite(v):
            if abs(fixed[ids[node]] - v) > 1e-8:
                raise ValueError("Incompatible perfect contact or pole.")
            fixed[ids[node]] = v
    lock = np.isfinite(fixed)
    if not conduct:
        if not lock.all():
            raise ValueError("Missing temperature coverage. Supply a map or conduct.")
        values = fixed[ids]
        return result(values, np.zeros(n), 0)
    if not lock.any():
        raise ValueError("No prescribed temperatures.")
    T = np.where(lock, fixed, np.mean(fixed[lock]))
    labels[~np.isfinite(known)] = "conducted"
    trips = ids[np.vstack([local, *[idx for idx, _ in joints]])]
    row = np.repeat(trips, 4, axis=1).ravel()
    col = np.tile(trips, (1, 4)).ravel()
    for iteration in range(1, 101):
        temp = transfer(T[ids])
        k = np.array(
            [
                m.sections.conductance(w, u, r, t)
                for w, u, r, t in zip(m.wall, m.u, m.reference[:, 0], temp, strict=True)
            ]
        )
        blocks = (B.swapaxes(1, 2) @ k @ B) * m.weight[:, None, None]
        if joints:
            blocks = np.concatenate([blocks, np.array([v for _, v in joints])])
        K = coo_matrix((blocks.ravel(), (row, col)), shape=(len(T), len(T))).tocsc()
        K.eliminate_zeros()
        if iteration == 1:
            count, group = connected_components(K, directed=False)
            if len(np.unique(group[lock])) != count:
                raise ValueError("Each conducting component needs a prescribed temperature.")
        new = T.copy()
        if not lock.all():
            new[~lock] = spsolve(K[~lock][:, ~lock], -K[~lock][:, lock] @ T[lock])
        change = np.max(abs(new - T))
        T = new
        if change < 1e-9:
            if T.min() < fixed[lock].min() - 1e-7 or T.max() > fixed[lock].max() + 1e-7:
                raise ArithmeticError("Thermal overshoot. Refine the surface mesh.")
            values = T[ids]
            return result(values, K @ T, iteration)
    raise ArithmeticError("Conductivity iteration failed to converge.")
