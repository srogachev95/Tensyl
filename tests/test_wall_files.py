"""A saved wall must preserve the depth and material of each strip."""

import numpy as np
import pytest

import tensyl as ts
from tensyl import study
from tensyl.io import from_json, to_json
from tests.test_wall import draw
from tests.test_wall_reference import CASES


@pytest.mark.parametrize("name", CASES)
def test_all_layers_round_trip(name):
    wall = draw(name)
    saved = study.capture(wall, id=name, units="in-lbf")
    restored = study.prepare(study.parse(saved.yaml())).sections["wall1"]
    for other in [restored, from_json(to_json(wall))]:
        assert isinstance(other, ts.Wall)
        assert other.layers == wall.layers
        assert other.datum == wall.datum
        np.testing.assert_array_equal(other.abd, wall.abd)
        np.testing.assert_array_equal(other.thermal, wall.thermal)
        assert other.areal_mass == wall.areal_mass


def test_count_needs_the_meridian():
    d = study.parse(study.example("tank")).model_dump()
    rib = d["walls"]["grid"]["layers"][0]["ribs"][0]
    rib.pop("pitch")
    rib["count"] = 120
    grid = study.parse(d).walls["grid"]
    wall = grid.build({"aluminum": ts.IsotropicMaterial(70e9, 0.33)}, grid.dimensions(1.5))
    assert wall.dimensions["stringer_pitch"] == pytest.approx(2 * np.pi * 1.5 / 120)
    rib["angle"] = 0.25
    with pytest.raises(ValueError, match="axis 1"):
        study.parse(d)


def test_supplied_section_round_trip():
    wall = draw("sandwich_30_mil")
    original = ts.Section(
        wall.abd, shear=wall.shear, thermal=wall.thermal, height=0.56, areal_mass=wall.areal_mass
    )
    spec = study.capture(original, id="supplied", units="in-lbf")
    copy = study.prepare(study.parse(spec.yaml())).sections["wall1"]
    assert type(copy) is ts.Section
    for k in ("abd", "thermal", "height", "areal_mass", "shear"):
        np.testing.assert_array_equal(getattr(original, k), getattr(copy, k))
