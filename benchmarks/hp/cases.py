"""Dimensions in SI. See docs/validation/hp.md for load and support assumptions."""

import tensyl as ts
from benchmarks.orthogrid_cylinders import DIMENSIONS
from benchmarks.wavelet.moving import LAND, PANEL
from tensyl import study

INCH = 0.0254
KIP = 4448.2216152605
PSI = KIP / (1000 * INCH**2)


def barrel(elements):
    t, height, rings, stringers = (v * INCH for v in DIMENSIONS[0])
    metal = ts.IsotropicMaterial(11e6 * PSI, 0.33)
    panel = ts.orthogrid(
        skin=t,
        total_height=height,
        material=metal,
        side="inward",
        stringers=ts.Rib(width=t, pitch=stringers),
        rings=ts.Rib(width=t, pitch=rings),
    )
    gauge = 0.325 * INCH
    stock = ts.Wall(ts.Sheet(gauge, metal), offset=(t - gauge) / 2)
    radius = 50 * INCH - t / 2
    strip = ts.Land(count=6, wall=stock, width=4 * INCH, angle=2 * INCH / radius)
    part = ts.Shell(
        surface=ts.Cylinder(radius, 100 * INCH), wall=panel, elements=elements, regions=(strip,)
    )
    base = ts.Assembly({"barrel": part}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge(radial=True, rotation=True, circumferential=True)
    )
    return base, ts.Case("Axial compression", axial_force=-1000 * KIP, caps=True)


def dome(elements):
    surface = ts.EllipsoidalHead(
        radius=50 * INCH, depth=0.67 * 50 * INCH, end="end", cut_radius=24 * INCH
    )
    strip = ts.Land(count=10, wall=LAND, span=0.08, angle=0.04)
    part = ts.Shell(surface=surface, wall=PANEL, elements=elements, regions=(strip,))
    base = ts.Assembly({"dome": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())
    return base, ts.Case("External pressure", pressure=-1e6, caps=True)


def stage(level):
    prepared = study.prepare(study.parse(study.example("stage")))
    return prepared.model.refine(level), prepared.cases["ascent"]


def downcomer(elements, *, length=100):
    metal = ts.IsotropicMaterial(11e6 * PSI, 0.33)
    part = ts.Shell(
        surface=ts.Cylinder(6 * INCH, length * INCH),
        wall=ts.Wall(ts.Sheet(0.060 * INCH, metal)),
        elements=elements,
    )
    base = ts.Assembly({"tube": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())
    return base, ts.Case("External pressure", pressure=-0.1e6, caps=True)
