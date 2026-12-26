"""One-sided virtual work on the same deformed edge, per reference length.

Integrate the derivative along the bond by its two end values, including
the end contribution of twisting moments. Only the transverse derivative
of the bending action needs one-sided numerical differentiation.
"""

import sys

import numpy as np
from scipy.special import roots_legendre

from tensyl.shells.element import bond, energy, harmonics
from tensyl.shells.element.mesh import interpolate

from .finite_check import problem
from .study import emit


def spin(v):
    return np.stack((0 * v[:, 0], -v[:, 2], v[:, 1]), axis=1)


def stations(length, elements, centers, width, points):
    """Integrate each requested averaging interval in separate element pieces."""
    cuts = np.arange(elements + 1) * length
    a, b = centers - width / 2, centers + width / 2
    if np.any(a <= 0) or np.any(b >= cuts[-1]) or width <= 0:
        raise ValueError("Choose an interior interval with positive length.")
    if np.any(abs(np.r_[a, b][:, None] - cuts) < 1e-12):
        raise ValueError("Place both ends of each averaging interval inside elements.")
    xi, w = roots_legendre(points)
    s, weights = [], []
    for i, (start, end) in enumerate(zip(a, b, strict=True)):
        edges = np.r_[start, cuts[(cuts > start) & (cuts < end)], end]
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            s.extend(lo + (hi - lo) * (1 + xi) / 2)
            weights.extend((hi - lo) / (2 * width) * w[:, None] * np.eye(len(centers))[i])
    return np.r_[s, a, b], np.asarray(weights).T


def _field(system, q, s, edge, half, stock, h):
    model = system.model
    R = system.ref[0]
    part = next(iter(model.base.assembly.parts.values()))
    e = np.floor(s / half.length).astype(int)
    t = s / half.length - e
    local = q[system.layout.band.indices].reshape(len(system.mesh.indices), 12, -1)
    _, shape, _ = interpolate(part, e, t[:, None])
    values = np.einsum("pdci,piw->pdcw", shape[:, 0], local[e])
    # Keep the one-sided stencil within the first piece of the radial lift.
    strip = next(i for i in model.space.intervals if i.owner.endswith(":stock"))
    width = R * strip.length / 2
    direction = half.side if stock else -half.side
    dy = np.minimum(h, 0.125 * 4 * width * t * (1 - t))
    if not np.all(dy > 0):
        raise ValueError("Move the requested station off the element boundary.")
    distance = dy[:, None] * np.arange(5)
    theta = edge + direction * distance / R
    phi = model.space.at(theta, side="right" if direction > 0 else "left")
    field = harmonics.fields(values[:, None], phi, np)
    if stock:
        for i in np.unique(e):
            pick = e == i
            data = np.zeros((3, 4, 8))
            data[0] = (half.mapping @ local[i].ravel()).reshape(4, 8)
            delta = bond.lift(
                data,
                R,
                half.length,
                width,
                np.repeat(t[pick] * half.length, 5),
                distance[pick].ravel(),
                side=direction,
            )
            field[pick, :, :, 1] += delta[0].reshape(-1, 5, 6)
    return field, direction * dy / R


def _actions(system, q, s, edge, half, stock, h):
    field, step = _field(system, q, s, edge, half, stock, h)
    mesh = system.mesh
    C, thermal = (system.section, system.thermal) if stock else (mesh.abd[0], mesh.thermal[0])
    offset = system.case.delta_temperature * thermal
    G = np.empty_like(field)
    for x, g in zip(field.reshape(-1, 18), G.reshape(-1, 18), strict=True):
        energy.gradient(x, system.ref, C, offset, np.zeros(2), g)
    axial = field[:, 0, 1] + [1, 0, 0]
    R = system.ref[0]
    across = field[:, 0, 3] + spin(field[:, 0, 0]) + [0, 0, R]
    normal = np.cross(across, axial)
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    tangent = axial / np.linalg.norm(axial, axis=1)[:, None]
    slope = G[:, 0, 5]
    derivative = np.einsum("k,ski->si", [-25, 48, -36, 16, -3], G[:, :, 5]) / (12 * step[:, None])
    force = R * (G[:, 0, 3] - derivative + spin(slope))
    along = np.sum(axial * across, axis=1) / np.sum(axial**2, axis=1)
    end = R * (G[:, 0, 4] + along[:, None] * slope)
    moment = R * np.sum(np.cross(across, slope) * tangent, axis=1)
    return force, end, moment, normal


def compare(system, q, centers, width=0.2, points=8, h=0.0001):
    """Return signed axial, radial and hoop tractions and the edge couple."""
    stock = next(i for i in system.model.space.intervals if i.owner.endswith(":stock"))
    s, W = stations(system.halves[0].length, len(system.mesh.indices), centers, width, points)
    n = W.shape[1]
    readings = []
    for half, edge in zip(system.halves, (stock.start, stock.start + stock.length), strict=True):
        normals = []
        matrix = []
        for inside in (False, True):
            force, end, moment, normal = _actions(system, q, s, edge, half, inside, h)
            left, right = np.split(end[n:], 2)
            matrix.append(np.column_stack((W @ force[:n] - (right - left) / width, W @ moment[:n])))
            normals.append(normal)
        gap = np.linalg.norm(normals[0] - normals[1], axis=1)
        readings.append(
            dict(
                theta=edge % (2 * np.pi),
                normal_gap=float(np.max(gap)),
                panel=matrix[0].tolist(),
                stock=matrix[1].tolist(),
            )
        )
    return readings


def run(kind, elements=4, cutoff=6, degree=4, *, order=8):
    system = problem(kind, elements, cutoff, 6, degree, order)
    solution = system.solve(tolerance=1e-9)
    centers = np.linspace(0.213, 1.787, 9)
    results = compare(system, solution.q, centers)
    finer = compare(system, solution.q, centers, points=12, h=0.00005)
    changes = []
    for a, b in zip(results, finer, strict=True):
        for face in ("panel", "stock"):
            changes.append(abs(np.asarray(a[face]) - np.asarray(b[face])))
    return dict(
        kind=kind,
        elements=elements,
        cutoff=cutoff,
        degree=degree,
        lift_order=order,
        residual=solution.residual,
        centers=centers.tolist(),
        width=0.2,
        readings=finer,
        rule_change=np.max(changes, axis=(0, 1)).tolist(),
    )


SMALL = ((4, 6, 4), (8, 6, 4), (8, 12, 4), (8, 12, 6), (16, 12, 6))
WIDER = ((16, 18, 6), (16, 24, 6), (16, 24, 8), (16, 24, 10), (32, 24, 10))
CIRCLE = ((32, 36, 8), (32, 36, 10), (64, 36, 10))
SECTOR = (
    (32, 36, 8),
    (32, 36, 10),
    (32, 48, 10),
    (64, 48, 10),
    (64, 36, 10),
    (64, 48, 8),
    (96, 48, 10),
    (128, 48, 10),
)


TWIST = (
    (96, 48, 12, 8),
    (96, 48, 14, 8),
    (96, 48, 16, 8),
    (96, 60, 16, 8),
    (128, 60, 16, 8),
    (96, 48, 16, 16),
    (96, 48, 16, 24),
    (96, 48, 18, 24),
)


def cases(kind):
    if kind in ("tension", "thermal"):
        return SMALL
    if kind not in ("twist", "heated", "bend"):
        raise ValueError("Use a finite strip fixture.")
    return SMALL + WIDER + (CIRCLE if kind == "bend" else SECTOR)


def summary(row):
    """Keep the locations and both work-conjugate readings of each worst jump."""
    centers = np.asarray(row["centers"])
    if (
        row["width"] != 0.2
        or len(centers) != 9
        or not np.allclose(centers, np.linspace(0.213, 1.787, 9), rtol=0, atol=1e-12)
    ):
        raise ValueError("Compare the same 200 mm averages.")
    edges = row["readings"]
    data = np.array([[e[face] for face in ("panel", "stock")] for e in edges])
    if (
        data.shape != (2, 2, 9, 4)
        or not np.isfinite(data).all()
        or not 0 <= row["residual"] <= 1e-9
    ):
        raise ValueError("Incomplete equilibrium or edge readings.")
    gap = max(e["normal_gap"] for e in edges)
    if not 0 <= gap < 1e-10:
        raise ValueError("The two sides lost the common tangent plane.")
    diff = data[:, 1] - data[:, 0]

    def locate(jump, cols):
        edge, station = np.unravel_index(np.argmax(jump), jump.shape)
        return dict(
            theta=edges[edge]["theta"],
            s=centers[station],
            panel=data[edge, 0, station, cols].tolist(),
            stock=data[edge, 1, station, cols].tolist(),
            difference=jump[edge, station],
        )

    return dict(
        kind=row["kind"],
        space=[row[k] for k in ("elements", "cutoff", "degree")],
        force=locate(np.linalg.norm(diff[:, :, :3], axis=-1), slice(0, 3)),
        couple=locate(abs(diff[:, :, 3]), 3),
        normal_gap=gap,
        rule_change=row["rule_change"],
    )


def audit(records):
    from .review import rows

    expected = {
        (kind, *trial)
        for kind in ("tension", "thermal", "heated", "twist", "bend")
        for trial in cases(kind)
    }
    if records is None:
        records = rows("finite/seam") + rows("finite/wider")
    scores = [summary(row) for row in records]
    if (
        len(records) != len(expected)
        or {(row["kind"], *row["space"]) for row in scores} != expected
    ):
        raise ValueError("Missing or duplicate seam comparisons.")
    return scores


if __name__ == "__main__":
    if sys.argv[1:] == ["audit"]:
        for result in audit(None):
            emit(**result)
    elif sys.argv[1:] == ["radial"]:
        for elements, cutoff, degree, order in TWIST:
            emit(**run("twist", elements, cutoff, degree, order=order))
    elif len(sys.argv) == 2:
        kind = sys.argv[1]
        for elements, cutoff, degree in cases(kind)[len(SMALL) :]:
            emit(**run(kind, elements, cutoff, degree))
    else:
        for kind in ("tension", "thermal", "heated", "twist", "bend"):
            for elements, cutoff, degree in SMALL:
                emit(**run(kind, elements, cutoff, degree))
