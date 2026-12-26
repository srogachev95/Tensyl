"""Check finite bond equilibrium against an exact stretch and separate refinements."""

from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

import tensyl as ts
from tensyl.shells.system.compact import Fit

from .finite import Cylinder
from .study import emit


def specimen(kind, elements, cutoff, quadrature, degree):
    # A centered strip and zero Poisson ratio admit a uniform axial stretch.
    # Load the eccentric section in the two moment comparisons.
    metal = ts.IsotropicMaterial(70e9, 0, density=2700, alpha=23e-6)
    stock = replace(metal, alpha=12e-6)
    if kind == "thermal":
        # A free hoop strain changes the radius at the clamped cut, so
        # reserve the exact comparison for axial expansion alone.
        metal = ts.OrthotropicPlyMaterial(
            70e9, 70e9, 35e9, 0, 35e9, 35e9, density=2700, alpha1=23e-6, alpha2=0
        )
        stock = replace(metal, alpha1=12e-6)
    panel = ts.Wall(ts.Sheet(0.006, metal))
    offset = 0.002 if kind in ("bend", "twist") else 0.0
    strip = ts.Wall(ts.Sheet(0.010, stock), offset=offset)
    count = 1 if kind == "bend" else 6
    shell = ts.Shell(surface=ts.Cylinder(1.0, 2.0), wall=panel, elements=elements)
    model = (
        ts.Assembly({"wall": shell})
        .prepare(
            start=ts.Edge.clamped(),
            end=ts.Edge(),
            quadrature=quadrature,
        )
        .with_regions({"wall": (ts.Land(wall=strip, count=count, width=0.2, angle=0.217),)})
    )
    fit = Fit(stock=degree, panel=degree, reach=0.125, sharp=True)
    return model.fourier(range(0, cutoff + 1, count), enrichment=fit)


def problem(kind, elements, cutoff, quadrature, degree, order):
    if kind not in ("tension", "thermal", "heated", "bend", "twist"):
        raise ValueError("Select a finite strip fixture.")
    axial = kind in ("tension", "thermal", "heated")
    base = specimen(kind, elements, cutoff, quadrature, degree)
    dt = 18 if kind in ("thermal", "heated") else 0
    case = ts.Case(name=kind, axial_force=2e5 if axial else 0, delta_temperature=dt, caps=axial)
    loads = {"bend": (ts.BendingMoment(moment=9e4),), "twist": (ts.Torque(torque=9e4),)}
    return Cylinder(base, case, order, loads=loads.get(kind, ()))


def compare(kind, elements=2, cutoff=6, quadrature=5, degree=4, order=6):
    system = problem(kind, elements, cutoff, quadrature, degree, order)
    base, case = system.model, system.case
    dt = case.delta_temperature
    solved = system.solve(tolerance=1e-9)
    q = solved.q.reshape(-1, base.width)
    start = 2 * np.pi * solved.constrained.reshape(-1, base.width)[:6]
    row = dict(
        kind=kind,
        elements=elements,
        cutoff=cutoff,
        degree=degree,
        quadrature=quadrature,
        order=order,
        pressure=case.pressure,
        axial=case.axial_force,
        temperature=dt,
        iterations=solved.iterations,
        residual=solved.residual,
        axial_start=start[0, 0] - case.axial_force,
        axial_motion=q[-6, 0],
    )
    if case.axial_force:
        area = (2 * np.pi - 1.2) * 0.006 + 1.2 * 0.010
        thermal = dt * ((2 * np.pi - 1.2) * 0.006 * 23e-6 + 1.2 * 0.010 * 12e-6)

        def force(stretch):
            return 70e9 * stretch * (area * (stretch * stretch - 1) / 2 - thermal)

        stretch = brentq(lambda a: force(a) - case.axial_force, 1, 1.01, xtol=1e-15)
        if kind == "heated":
            row.update(
                axial_only_motion=2 * (stretch - 1),
                axial_only_force=force(1 + q[-6, 0] / 2),
                mean_end_radial=q[-4, 0],
            )
        else:
            row.update(exact_motion=2 * (stretch - 1), recovered_force=force(1 + q[-6, 0] / 2))
    elif kind == "twist":
        # The prescribed traction acts in the original hoop direction at
        # the displaced end. Its axial moment uses the current radius.
        row.update(hoop_motion=q[-2, 0], reaction=start[4, 0], end=9e4 * (1 + q[-4, 0]))
    else:
        # Ring axial traction is proportional to cos(theta). Account for
        # both tangential and radial translations in the current lever.
        space = base.space
        c, s = np.cos(space.theta), np.sin(space.theta)
        values = space.phi[:, 0]
        lever = c * (1 + values @ q[-4]) - s * (values @ q[-2])
        row.update(
            radial_motion=q[-4, 1],
            reaction=start[0, 1] - start[3, 1],
            end=2 * 9e4 * (space.weights @ (lever * c)),
        )
    return row


if __name__ == "__main__":
    for kind in ("tension", "thermal", "heated", "twist", "bend"):
        for options in (
            {},
            {"quadrature": 8, "order": 10},
            {"elements": 4},
            {"degree": 6},
            {"cutoff": 12},
            {"elements": 8},
            {"elements": 16},
        ):
            emit(**compare(kind, **options))
