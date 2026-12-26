"""Population indexing, independent load axes and slopes at fixed layer dimensions."""

import tracemalloc

import numpy as np
import pytest

from tensyl.wall import Grid, Rib, Sheet, Wall, orthogrid
from tests.test_wall import al, draw
from tests.test_wall_reference import CASES, _check_properties


def test_independent_design_and_load_axes():
    wall = orthogrid(
        skin=np.array([0.1, 0.12])[:, None],
        total_height=[0.6, 0.65, 0.7],
        stringers=Rib(np.array([0.08, 0.09, 0.12]), 4),
        rings=Rib(0.12, 6),
        material=al,
        side="inward",
    )
    assert wall.shape == (2, 3)
    loads = dict(
        membrane_force=[[1, 2, 3], [5, 0, 0]], moment=[1, 3, 0], delta_temperature=[30, -35]
    )
    state = wall.solve(**loads)
    assert state.shape == (2, 3, 2)
    stresses = state.sheet_stress()
    ribs = state.rib_stress()
    assert stresses.shape == (2, 3, 2, 1, 2, 3)
    for i in range(6):
        one = wall.take(i)
        ij = np.unravel_index(i, wall.shape)
        assert one.shape == ()
        np.testing.assert_allclose(one.abd, wall.abd[ij])
        np.testing.assert_allclose(one.thermal, wall.thermal[ij])
        np.testing.assert_allclose(one.areal_mass, wall.areal_mass[ij])
        np.testing.assert_allclose(one.solve(**loads).sheet_stress(), stresses[ij])
        np.testing.assert_allclose(one.solve(**loads).rib_stress(), ribs[ij])
    np.testing.assert_array_equal(wall.take([5, 2]).height, [0.7, 0.7])


def test_invalid_neighbors():
    wall = draw("orthogrid_inward")
    many = wall.resize(
        web_height=[0.5, 0, 0.5, 0.5, 0.5], stringer_width=[0.08, 0.08, 4.0, np.nan, 0.08]
    )
    assert many.valid.tolist() == [True, False, False, False, True]
    assert many.diagnostic[1] == "web_height_nonpositive"
    assert "stringer_width" in many.diagnostic[2]
    assert "stringer_width" in many.diagnostic[3]
    for field in ("abd", "areal_mass", "faces", "thermal"):
        rows = getattr(many, field)
        assert np.isnan(rows[1:4]).all()
        np.testing.assert_allclose(rows[0], getattr(wall, field))
        np.testing.assert_allclose(rows[4], getattr(wall, field))
    with pytest.raises(ValueError, match="web_height"):
        many.take(1)
    with pytest.raises(ValueError, match="stringer_width"):
        wall.resize(stringer_width=7)
    assert wall.dimensions["web_height"] == 0.5


@pytest.mark.parametrize("name", ["orthogrid_inward", "orthogrid_outward"])
def test_derivatives(name):
    wall = draw(name)
    slopes = wall.derivatives()
    assert slopes.keys() == wall.dimensions.keys()
    np.testing.assert_allclose(slopes["offset"].faces, 1.0)
    for key, expected in CASES[name]["expected"]["derivatives"].items():
        s = slopes[key]
        _check_properties(s.abd, s.areal_mass, s.thermal, expected)


def test_repeated_names_and_moving_faces():
    wall = Wall(Sheet(0.1, al), Sheet(0.2, al), datum="outer")
    np.testing.assert_allclose(wall.derivatives()["skin_2_thickness"].faces, [-1, -1, 0])
    assert wall.resize(skin_1_thickness=0.2).height == pytest.approx(0.4)


def test_chunk_storage():
    tracemalloc.start()
    try:
        wall = Wall(
            Sheet(np.linspace(0.08, 0.1, 1000)[:, None], al),
            Grid(0.5, al, Rib(np.linspace(0.07, 0.12, 2000), 4)),
        )
        assert wall.shape == (1000, 2000)
        for start in range(0, 2_000_000, 10000):
            assert wall.take(np.arange(start, start + 10000)).abd.shape == (10000, 6, 6)
        assert tracemalloc.get_traced_memory()[1] < 10_000_000
    finally:
        tracemalloc.stop()


def test_bad_row_does_not_poison_solve():
    wall = draw("orthogrid_inward")
    many = wall.resize(stringer_pitch=[4.0, 0.0, 5.0])
    loads = dict(membrane_force=[1, 2, 3], moment=[0, 0, 0])
    state = many.solve(**loads)
    np.testing.assert_allclose(state.strain[0], wall.solve(**loads).strain)
    assert np.isnan(state.strain[1]).all()
    assert np.isfinite(state.strain[2]).all()
