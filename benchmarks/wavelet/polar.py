"""Shrink two regular Fourier caps on a sphere under signed pressure.

Keep the six pieces of stock between the same two latitude circles.
Only their displacement supports continue toward the pole. Never form
the aperture on a cap or evaluate a shell strain on the axis.
"""

import numpy as np

import tensyl as ts
from tensyl.geometry.meridian import meridian
from tensyl.shells.system.compact import parent
from tensyl.shells.system.fourier import restriction

from .moving import PANEL, PERIOD, Strip, displacement, rule, stiffness
from .study import emit

R = 1.5
EXTENT = (0.25, 0.75)


def sphere(elements):
    shell = ts.Shell(surface=ts.Sphere(R), wall=PANEL, elements=elements)
    return ts.Assembly({"wall": shell}).prepare(quadrature=6)


def load(base, strip, pressure, cap, bands, degree):
    """Apply pressure along the outward normal and integrate each angular mean."""
    m = base._mesh
    part = base.assembly.parts["wall"]
    z, w = rule(degree + 1)
    averages = (w / 2) @ parent((z + 1) / 2, degree)[:, 0]
    n = 2 * bands + degree - 2
    force = np.zeros((m.size, n))
    free = np.ones_like(force, dtype=bool)
    case = ts.Case(name="pressure", pressure=pressure)
    free[restriction(base, case, 0).fixed, 0] = False
    for j in range(bands):
        bc = restriction(base, case, 6 * (j + 1))
        free[bc.fixed, 1 + 2 * j : 3 + 2 * j] = False
    active = (part.stations > cap) & (part.stations < 1 - cap)
    free[:, 2 * bands + 1 :] = np.repeat(active, 6)[:, None]
    for e, ids in enumerate(m.indices):
        for j, x in enumerate(rule(m.quadrature)[0]):
            u = (e + (x + 1) / 2) / part.elements
            mu = np.zeros(n)
            mu[0] = 1
            if cap < u < 1 - cap:
                span = strip.geometry(meridian(part.surface, u), u)[1][0]
                mu[2 * bands + 1 :] = averages * span / PERIOD
            _, tx, tr, _ = m.reference[e, j]
            normal = np.array([-tr, tx, 0])
            projection = normal @ m.shape[e, j, 0]
            force[ids] += pressure * m.weights[e, j] * np.outer(projection, mu)
    return force.ravel(), np.flatnonzero(free)


def trial(elements, cap, *, pressure=1e5, bands=4, degree=8):
    base = sphere(elements)
    strip = Strip(angle=0, sweep=0, taper=0)
    K = stiffness(
        base,
        strip,
        path="moving",
        extent=EXTENT,
        cap=cap,
        bands=bands,
        degree=degree,
        points=8 * bands + 6,
    )
    force, free = load(base, strip, pressure, cap, bands, degree)
    q = displacement(K, force, free)
    residual = K @ q - force
    if not np.isfinite(q).all():
        raise ArithmeticError("Singular polar constraint.")
    n = 2 * bands + degree - 2
    values = q.reshape(-1, 6, n)
    # Test both a transverse cut and the two poles. Use the radial
    # average at the equator, including the polynomial contribution.
    z, w = rule(degree + 1)
    means = ((w / 2) @ parent((z + 1) / 2, degree)[:, 0]) * strip.width / (R * PERIOD)
    equator = values[elements // 2, 2]
    return dict(
        elements=elements,
        cap=cap,
        pressure=pressure,
        bands=bands,
        degree=degree,
        coordinates=len(free),
        diameter=values[-1, 0, 0] - values[0, 0, 0],
        radial=equator[0] + means @ equator[2 * bands + 1 :],
        work=2 * np.pi * (force @ q),
        balance=np.linalg.norm(residual[free]) / np.linalg.norm(force[free]),
        axial_reaction=2 * np.pi * residual[0],
    )


if __name__ == "__main__":
    for elements, bands in ((32, 2), (64, 2), (128, 2), (128, 4), (256, 4)):
        for cap in (1 / 4, 3 / 16, 1 / 8, 1 / 16):
            emit(**trial(elements, cap, bands=bands))
    emit(**trial(128, 1 / 16, pressure=-1e5))
    for bands in (6, 8, 10, 12):
        emit(**trial(128, 1 / 16, bands=bands))
    for elements, cap in ((128, 1 / 8), (256, 1 / 8), (256, 1 / 16), (512, 1 / 16)):
        emit(**trial(elements, cap, bands=12))
