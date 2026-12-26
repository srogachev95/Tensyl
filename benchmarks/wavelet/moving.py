"""A linear comparison of fixed and moving clamped polynomials on one sector.

Apply an axial force pair and a small radial cosine load at midlength.
Use the same physical land in both calculations. The support follows
the drawing in one calculation. Compare a fixed interval at midlength and
a separate fixed interval for each node. Hold the number of columns
fixed when differentiating.
"""

from dataclasses import dataclass, replace
from functools import lru_cache
from time import perf_counter

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve
from scipy.special import roots_legendre

import tensyl as ts
from tensyl.geometry.meridian import ProfileSlice, meridian
from tensyl.shells.element.kinematics import measures
from tensyl.shells.system import moving

from .study import emit

PERIOD = np.pi / 3
MATERIAL = ts.IsotropicMaterial(70e9, 0.27)
PANEL = ts.Wall(ts.Sheet(0.01, MATERIAL))
LAND = ts.Wall(ts.Sheet(0.014, MATERIAL), offset=-0.002)
PROFILES = {
    "straight": ts.Cylinder(1.5, 3),
    "growing": ts.ConicalFrustum(1.0, 2.0, 3.0),
    "shrinking": ts.ConicalFrustum(2.0, 1.0, 3.0),
    "sphere": ProfileSlice(ts.Sphere(1.7), 0.21, 0.79),
    "ellipsoid": ts.EllipsoidalHead(radius=1.6, depth=2.4, end="end", cut_radius=0.5),
    "knuckle": ts.CircularArc(radius_start=1.0, radius=2.0, angle_start=-0.4, angle_end=0.2),
}


@dataclass(frozen=True)
class Strip:
    width: float = 0.2
    angle: float = 0.013
    sweep: float = 0.08
    taper: float = 0.2

    def geometry(self, g, u):
        x = u - 0.5
        center = moving.arc(g, (self.angle + self.sweep * x, self.sweep, 0))
        width = moving.arc(g, (self.width * (1 + self.taper * x), self.width * self.taper, 0))
        radius = moving.arc(g, (g.radius, g.radius_u, g.radius_uu))
        return center, moving.aperture(width, radius)


@lru_cache(maxsize=4)
def rule(n):
    return roots_legendre(n)


def quadrature(strip, supports, n):
    c, a = strip[0][0], strip[1][0]
    edges = []
    for (d, *_), (b, *_) in (strip, *supports):
        edges.extend((d - b / 2, d + b / 2))
    if max(abs(np.real(x)) for x in edges) >= PERIOD / 2:
        raise ValueError("Keep this comparison within the centered sector.")
    cuts = np.array([-PERIOD / 2, *sorted(set(edges), key=np.real), PERIOD / 2])
    nodes, weights = rule(n)
    half = np.diff(cuts)[:, None] / 2
    theta = (cuts[:-1, None] + half * (1 + nodes)).ravel()
    inside = abs(theta.real - np.real(c)) < np.real(a) / 2
    w = (half * weights / PERIOD).ravel()
    if not np.allclose(w[inside].sum(), a / PERIOD, atol=1e-13, rtol=0):
        raise ArithmeticError("A moving edge lost part of the physical land.")
    return theta, w, inside


def angular(theta, support, degree, bands):
    n = 6 * np.arange(1, bands + 1)
    x = theta[:, None] * n
    values = np.zeros((len(theta), 6, 2 * bands + 1), dtype=x.dtype)
    values[:, 0, 0] = 1
    for i, j in enumerate((0, 3, 5)):
        values[:, j, 1::2] = n**i * np.cos(x + i * np.pi / 2)
        values[:, j, 2::2] = n**i * np.sin(x + i * np.pi / 2)
    if degree == 3:
        return values
    local = moving.columns(theta, support[0], support[1], PERIOD, degree)
    return np.concatenate((values, local), axis=2)


def strain(shape, reference, functions):
    # Differentiate the same strain at rest and apply the product rule
    # to every meridian component, including twist and axial curvature.
    h = 1e-25
    tests = 1j * h * np.eye(18).reshape(18, 6, 3)
    B = measures(tests, np.broadcast_to(reference, (18, 4)))[0].imag.T / h
    # Each half of the meridian operator multiplies the coordinates
    # at one end. Use that node's own angular support on both elements.
    parts = np.split(shape, len(functions), axis=-1)
    fields = np.concatenate(
        [
            moving.product(part[:, None], f[:, None, None])
            for part, f in zip(parts, functions, strict=True)
        ],
        axis=2,
    )
    matrix = fields.transpose(0, 3, 1, 2, 4).reshape(len(fields), 18, -1)
    return B @ matrix


def prepare(surface, elements):
    shell = ts.Shell(surface=surface, wall=PANEL, elements=elements)
    return ts.Assembly({"wall": shell}).prepare(
        start=ts.Edge.clamped(),
        end=ts.Edge(radial=True, circumferential=True, rotation=True),
        quadrature=6,
    )


def fixed(surface, strip, u):
    return tuple((v, 0, 0) for v, _, _ in strip.geometry(meridian(surface, u), u))


def blocks_for(base, strip, *, path, degree=6, bands=2, points=18, extent=(0.0, 1.0), cap=0.0):
    """Use fitted elements at the physical ends of the stock."""
    stations = base.assembly.parts["wall"].stations
    if extent[0] >= extent[1] or not all(x in stations for x in extent):
        raise ValueError("Place each end of the land at its own meridian node.")
    if cap and (
        path != "moving"
        or cap not in stations
        or 1 - cap not in stations
        or not 0 < cap <= extent[0] < extent[1] <= 1 - cap
    ):
        raise ValueError("Terminate the land at a fitted node before each Fourier cap.")
    m = base._mesh
    part = base.assembly.parts["wall"]
    n = 2 * bands + 1 + degree - 3
    dtype = np.result_type(*vars(strip).values(), float)
    xi = rule(m.quadrature)[0]
    blocks = []
    for e in range(len(m.indices)):
        local = np.zeros((12 * n, 12 * n), dtype=dtype)
        ends = part.stations[e : e + 2]
        if path == "middle":
            supports = [fixed(part.surface, strip, 0.5)]
        elif path == "nodal":
            supports = [fixed(part.surface, strip, u) for u in ends]
        elif path != "moving":
            raise ValueError("Choose middle, nodal or moving supports.")
        for j, x in enumerate(xi):
            u = ends[0] + (x + 1) / 2 * (ends[1] - ends[0])
            if u < cap or u > 1 - cap:
                # Never evaluate a physical strip on the polar cap.
                z, weight = rule(points)
                theta, w = z * PERIOD / 2, weight / 2
                phi = angular(theta, None, 3, bands)
                functions = [np.pad(phi, ((0, 0), (0, 0), (0, degree - 3)))]
                inside = np.zeros(points, dtype=bool)
            else:
                g = meridian(part.surface, u)
                edges = strip.geometry(g, u)
                if path == "moving":
                    supports = [edges]
                theta, w, inside = quadrature(edges, supports, points)
                if not extent[0] < u < extent[1]:
                    inside[:] = False
                functions = [angular(theta, support, degree, bands) for support in supports]
            B = strain(m.shape[e, j], m.reference[e, j], functions)
            for pick, C in ((inside, LAND.abd), (~inside, PANEL.abd)):
                values = B[pick].reshape(-1, 12 * n)
                forces = (w[pick, None, None] * (C @ B[pick])).reshape(-1, 12 * n)
                local += m.weights[e, j] * (values.T @ forces)
        blocks.append(local)
    ids = (n * m.indices[:, :, None] + np.arange(n)).reshape(len(blocks), -1)
    return ids, np.stack(blocks)


def assemble(ids, blocks):
    rows, cols = np.broadcast_arrays(ids[:, :, None], ids[:, None, :])
    return coo_matrix((np.ravel(blocks), (rows.ravel(), cols.ravel()))).tocsc()


def stiffness(base, strip, **kwargs):
    return assemble(*blocks_for(base, strip, **kwargs))


def loading(base, strip, degree, bands, points, station, *, path, dtype):
    n = 2 * bands + degree - 2
    force = np.zeros(base._mesh.size * n, dtype=dtype)
    force[0], force[-6 * n] = 1e6 / (2 * np.pi), -1e6 / (2 * np.pi)
    # Load per radian is (20 kN / pi) cos(6 theta). Include its
    # projections onto the local functions as the support changes.
    part = base.assembly.parts["wall"]
    if station not in part.stations or not 0 < station < 1:
        raise ValueError("Apply the radial load at an interior node.")
    mid = base._mesh.translations[np.searchsorted(part.stations, station), 1]
    support = fixed(part.surface, strip, 0.5 if path == "middle" else station)
    theta, w, _ = quadrature(support, [], points)
    phi = angular(theta, support, degree, bands)
    force[mid * n : (mid + 1) * n] = (2e4 / np.pi) * (w * np.cos(6 * theta)) @ phi[:, 0]
    return force


def displacement(K, force, free):
    q = np.zeros_like(force)
    A = K[free][:, free]
    D = diags(A.diagonal() ** -0.5)
    q[free] = D @ spsolve((D @ A @ D).tocsc(), D @ force[free], permc_spec="NATURAL")
    return q


def solve(base, strip, *, path, degree=6, bands=2, points=18):
    K = stiffness(base, strip, path=path, degree=degree, bands=bands, points=points)
    force = loading(base, strip, degree, bands, points, 0.5, path=path, dtype=K.dtype)
    n = 2 * bands + degree - 2
    free = np.arange(6 * n, len(force) - 6 * n + 1)
    q = displacement(K, force, free)
    residual = K @ q - force
    return dict(
        work=2 * np.pi * (q @ force),
        shortening=-q[-6 * n],
        axial_start=2 * np.pi * (residual[0] + force[0]),
        balance=np.linalg.norm(residual[free]) / np.linalg.norm(force[free]),
        coordinates=len(free),
    )


def compare(name, elements, path, degree=6, bands=2, points=18):
    base = prepare(PROFILES[name], elements)
    start = perf_counter()
    result = solve(base, Strip(), path=path, degree=degree, bands=bands, points=points)
    return dict(
        profile=name,
        elements=elements,
        path=path,
        degree=degree,
        bands=bands,
        points=points,
        seconds=perf_counter() - start,
        **result,
    )


def sensitivity(name, variable):
    base = prepare(PROFILES[name], 4)
    strip = Strip()

    def sample(delta):
        trial = replace(strip, **{variable: getattr(strip, variable) + delta})
        return solve(base, trial, path="moving")["work"]

    exact = sample(1e-24j).imag / 1e-24
    estimates = [(sample(h) - sample(-h)) / (2 * h) for h in (1e-3, 1e-4, 1e-5)]
    return dict(profile=name, variable=variable, derivative=exact, central=estimates)


if __name__ == "__main__":
    for name in PROFILES:
        for path in ("middle", "nodal", "moving"):
            for n, d, b, k in (
                (4, 6, 2, 18),
                (4, 6, 2, 26),
                (8, 6, 2, 18),
                (16, 6, 2, 18),
                (32, 6, 2, 18),
                (64, 6, 2, 18),
                (64, 8, 2, 18),
                (64, 6, 4, 24),
                (64, 8, 4, 24),
                (128, 8, 4, 24),
            ):
                emit(**compare(name, n, path, d, b, k))
        for variable in ("angle", "width", "sweep", "taper"):
            emit(**sensitivity(name, variable))
    for name in PROFILES:
        for n in (256, 512):
            emit(**compare(name, n, "moving", 8, 4, 24))
        for b in (6, 8):
            emit(**compare(name, 128, "moving", 8, b, 6 * b))
    for name in ("sphere", "ellipsoid"):
        emit(**compare(name, 1024, "moving", 8, 4, 24))
    emit(**compare("sphere", 128, "moving", 8, 10, 60))
