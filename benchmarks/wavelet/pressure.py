"""Check pressure work by the area vector on the deformed shell and both caps.

The reference potential includes end work through the divergence theorem.
Integrate normal virtual motion on each surface separately here.
"""

from dataclasses import replace

import numpy as np
from scipy.special import roots_legendre

import tensyl as ts
from tensyl.shells.element import bond, harmonics
from tensyl.shells.element.mesh import interpolate

from .finite import Cylinder
from .finite_check import specimen
from .study import emit


def surface(system, q, v, points=18, angular=48):
    """Return the two volume variations in m³ and both projected areas in m²."""
    space = system.model.space
    R = system.ref[0]
    part = next(iter(system.model.base.assembly.parts.values()))
    nodes, weights = roots_legendre(points)
    z, omega = roots_legendre(angular)
    stock = next(i for i in space.intervals if i.owner.endswith(":stock"))
    origin = stock.start
    reach = R * stock.length / 2
    # Cut the circle at the first edge. Retain the panel breaks even
    # though the pressure is uniform.
    fixed = [0.0, stock.length / 2, stock.length, space.period]
    for item in space.intervals:
        if item is not stock:
            fixed.extend(
                (u - origin) % space.period for u in (item.start, item.start + item.length)
            )
    length = system.halves[0].length
    area = []
    skin = 0.0
    for e, ids in enumerate(system.layout.band.indices):
        local = np.stack([q[ids], v[ids], np.zeros(len(ids))]).reshape(3, 12, -1)
        t = (nodes + 1) / 2
        if e == 0:
            t = np.r_[0.0, t]
        if e == part.elements - 1:
            t = np.r_[t, 1.0]
        _, shape, _ = interpolate(part, np.array(e), t)
        raw = np.einsum("pdci,viw->vpdcw", shape, local)
        traces = []
        for half in system.halves:
            edge = origin if half.side == 1 else origin + stock.length
            a, b = [space.at(edge, side=s) for s in ("left", "right")][:: half.side]
            traces.append(bond.traces(local, a, b, R))

        for j, u in enumerate(t):
            split = 2 * stock.length * u * (1 - u)
            cuts = np.array(sorted([*fixed, split, stock.length - split]))
            half_width = np.diff(cuts) / 2
            valid = half_width > 1e-13
            theta = (cuts[:-1][valid, None] + half_width[valid, None] * (1 + z)).ravel()
            w = (half_width[valid, None] * omega * system.model.repeats).ravel()
            phi = space.at(origin + theta)
            fields = harmonics.fields(raw[:, j, None], phi, np)
            for i, distance in enumerate((R * theta, R * (stock.length - theta))):
                pick = (distance > 0) & (distance < reach)
                extra = bond.lift(
                    traces[i], R, length, reach, length * u, distance[pick], side=1 - 2 * i
                )
                fields[..., 1][:, pick] += extra[:3]
            position = fields[0, :, 0].copy()
            position[:, 1] += R
            azimuth = fields[0, :, 3].copy()
            azimuth[:, 1] -= position[:, 2]
            azimuth[:, 2] += position[:, 1]
            if u == 0 or u == 1:
                area.append(0.5 * (w @ np.cross(position, azimuth)[:, 0]))
            else:
                tangent = fields[0, :, 1].copy()
                tangent[:, 0] += 1
                work = np.sum(fields[1, :, 0] * np.cross(azimuth, tangent), axis=1)
                skin += 0.5 * length * weights[j - int(e == 0)] * (w @ work)
    caps = area[1] * v[-6 * space.width] - area[0] * v[0]
    return skin, caps, area


def compare(pressure, elements, order, degree, *, steps=1, torque=0.0, quadrature=6):
    model = specimen("twist", elements, order, quadrature, degree)
    case = ts.Case("pressure", pressure=pressure, caps=True)
    loads = (ts.Torque(torque=torque),) if torque else ()
    system = Cylinder(model, case, loads=loads)
    unpressurized = Cylinder(model, replace(case, pressure=0.0), loads=loads)
    result = system.solve(tolerance=1e-9, steps=steps)
    q = result.q
    force = 2 * np.pi * (unpressurized.assemble(q, 1.0)[0] - system.assemble(q, 1.0)[0])
    v = np.random.default_rng(4283).normal(size=q.size)
    v[system.layout.band.fixed] = 0.0
    v[-6 * model.width] = 1
    coarse, end, _ = surface(system, q, v, 12, 12)
    skin, caps, areas = surface(system, q, v)
    return dict(
        pressure=pressure,
        elements=elements,
        order=order,
        degree=degree,
        quadrature=quadrature,
        steps=steps,
        torque=torque,
        residual=result.residual,
        iterations=result.iterations,
        extension=q[-6 * model.width],
        start=2 * np.pi * result.constrained[0],
        area=areas,
        cap_thrust=pressure * areas[1],
        work=force @ v,
        cap_work=pressure * caps,
        skin_work=pressure * skin,
        coarse=abs((force @ v) / pressure - coarse - end) / areas[1],
        relative=abs((force @ v) / pressure - skin - caps) / areas[1],
    )


if __name__ == "__main__":
    for pressure in (-2.0e4, 1.0e5):
        for elements, order, degree in ((4, 6, 4), (8, 12, 6), (16, 24, 8), (32, 36, 8)):
            emit(**compare(pressure, elements, order, degree))
        emit(**compare(pressure, 8, 12, 6, steps=4))
        emit(**compare(pressure, 8, 12, 6, torque=9e4))
    for pressure in (-2.0e4, 1.0e5):
        emit(**compare(pressure, 32, 36, 8, quadrature=12))
