"""Every design should recover the stress at its own fiber depth."""

import numpy as np
import pytest

import tensyl as ts
from tensyl.wall import Core, Grid, Rib, Sheet, Wall, isogrid, sandwich

pytest.importorskip("numba")
pytest.importorskip("polars")

al = ts.IsotropicMaterial(70e9, 0.3, 2700, 23e-6)
skin = Sheet(0.003, al)
grids = isogrid(
    skin=0.003,
    total_height=[0.020, 0.024],
    width=0.002,
    side_length=0.13,
    material=al,
    side="inward",
)
tees = Wall(
    skin,
    Grid(np.array([0.01, 0.012]), al, Rib(0.002, 0.1)),
    Grid(0.002, al, Rib(0.01, 0.1, GJ=1.0), name="flange"),
)
faces = sandwich(
    Sheet(np.array([0.002, 0.003]), al), Core(0.02, G13=1e8, G23=2e8, density=45), skin
)
load = ts.Case(name="heat", pressure=30000, caps=True, delta_temperature=10)
probe = ts.Probe("b", "sigma11", u=0.12, fiber="inward")


def cylinder(wall):
    return ts.Assembly(
        {"b": ts.Shell(surface=ts.Cylinder(1.0, 2.0), wall=wall, elements=12)}
    ).prepare(start=ts.Edge.clamped(), end=ts.Edge())


@pytest.mark.parametrize("walls", [grids, tees, faces, [grids.take(0), faces.take(1)]])
def test_sweep(walls):
    model = cylinder(Wall(skin))
    pop = model.sweep({"b": walls})
    table = pop.solve(load, probes={"stress": probe}, size=2)
    for i in (0, 1):
        drawing = walls[i] if isinstance(walls, list) else walls.take(i)
        one = cylinder(drawing)
        assert table["stress"][i] == pytest.approx(probe(one.solve(load)), rel=2e-9)
        assert table["mass"][i] == pytest.approx(one.assembly.mass)


@pytest.mark.parametrize(
    "walls,key", [(grids, "web_height"), (tees, "flange_height"), (faces, "skin_1_thickness")]
)
def test_moving_stress_point(walls, key):
    model = cylinder(walls.take(0))
    key = "b." + key
    result = model.solve(load).linearize({"stress": probe}, wrt=[key])
    x = model.dimensions[key]
    h = x * 1e-4

    def read(value):
        return probe(model.resize({key: value}).solve(load))

    assert result.gradient("stress")[key] == pytest.approx(
        (read(x + h) - read(x - h)) / (2 * h), rel=2e-5
    )
