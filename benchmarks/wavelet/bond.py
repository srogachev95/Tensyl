"""One strip loaded in tension, torsion and bending on the skin middle surface."""

from dataclasses import replace

import numpy as np

import tensyl as ts

from .integration import COARSE, Case, drawing, emit
from .selection import PANELS, STOCK


def fixture(angle, order, fit, elements=8):
    case = Case(elements=elements)
    cylinder = drawing(case, count=1, angle=angle).assembly
    base = cylinder.prepare(start=ts.Edge.clamped(), end=ts.Edge())
    radius = cylinder.parts["wall"].surface.radius
    edges = angle + np.array([-0.5, 0.5]) * case.width / radius
    return base.fourier(range(order + 1), enrichment=fit), radius, edges


def loads(angle):
    return [
        ("tension", ts.RingLoad(cosine=(10000, 0, 0)), 2 * np.pi * 10000),
        ("torsion", ts.Torque(torque=1e6), 1e6),
        ("bending", ts.BendingMoment(moment=1e6, angle=angle), 1e6),
    ]


def readings(model, radius, edges, angle):
    for name, load, magnitude in loads(angle):
        state = model.solve(ts.Case(name), loads=[load], geometry="linear")
        q = state.reactions[0]
        support = dict(
            tension=q[0, 0],
            torsion=radius * q[4, 0],
            bending=(radius * q[0, 1:3] - q[3, 1:3]) @ [np.cos(angle), np.sin(angle)],
        )
        result = {}
        for region in ("land", "acreage"):
            s = state.at("wall", u=0.5, theta=edges, region=region)
            result[region] = np.column_stack((s.membrane_force, s.moment)).tolist()
        yield dict(
            load=name,
            applied=magnitude,
            reaction=support[name],
            columns=model.width,
            **result,
        )


def report(name, fit, order, angle, elements):
    label = dict(angle=angle, name=name, order=order, elements=elements)
    try:
        for row in readings(*fixture(angle, order, fit, elements), angle):
            emit(**label, **row)
    except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
        emit(**label, status="unresolved", diagnostic=str(exc))


if __name__ == "__main__":
    for angle in (0.0, 0.217):
        for name, fit in [
            ("parent", COARSE),
            ("degree", replace(COARSE, stock=8, panel=9)),
            ("details", replace(COARSE, details=STOCK + PANELS)),
        ]:
            for order in (12, 24, 36, 48):
                report(name, fit, order, angle, 8)
    for elements in (16, 32):
        report("parent", COARSE, 48, 0.0, elements)
