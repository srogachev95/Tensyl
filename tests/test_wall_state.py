"""Balance the recovered stresses against the applied forces and moments."""

import numpy as np
import pytest

from tensyl.wall import Grid, MissingFeature, Rib, Section, Sheet, Wall
from tests.test_wall import al, draw, skin, web
from tests.test_wall_reference import CASES, LOAD, _assert_close


@pytest.mark.parametrize("name", CASES)
def test_reference_stresses_and_resultants(name):
    wall = draw(name)
    expected = CASES[name]["expected"]
    loads = LOAD.copy()
    if expected["thermal"] is None:
        with pytest.raises(ValueError, match="expansion"):
            wall.solve(**loads)
        loads["delta_temperature"] = 0.0
    state = wall.solve(**loads)
    _assert_close(state.sheet_stress(), expected["sheet_stress"])
    if "rib_stress" in expected:
        _assert_close(state.rib_stress(), expected["rib_stress"])
    np.testing.assert_allclose(
        state.load_split().sum(-2), np.r_[loads["membrane_force"], loads["moment"]], atol=2e-10
    )
    replay = wall.evaluate(
        strain=state.strain, curvature=state.curvature, delta_temperature=loads["delta_temperature"]
    )
    np.testing.assert_allclose(replay.moment, loads["moment"], atol=1e-11)


def test_face_integral_including_rib_torsion():
    wall = Wall(skin, Grid(0.5, al, Rib(0.08, 4)))
    state = wall.solve(**LOAD)
    low, high = state.sheet_stress()[0]
    ribs = state.rib_forces()
    n = 0.05 * (low + high) + np.array([ribs.axial[0] / 4, 0, 0])
    m = 0.1**2 / 12 * (high - low) + np.array(
        [(ribs.moment[0] + 0.3 * ribs.axial[0]) / 4, 0, -ribs.torque[0] / 8]
    )
    np.testing.assert_allclose(n, LOAD["membrane_force"])
    np.testing.assert_allclose(m, LOAD["moment"], atol=1e-12)


def test_free_heating_and_restraint():
    wall = Wall(skin, web)
    z = np.zeros(3)
    free = wall.solve(membrane_force=z, moment=z, delta_temperature=[30, -40])
    np.testing.assert_allclose(free.sheet_stress(), 0, atol=1e-10)
    np.testing.assert_allclose(free.rib_stress(), 0, atol=1e-10)
    held = wall.solve(membrane_force=[10, 0, 1], curvature=z)
    np.testing.assert_allclose(held.membrane_force, [10, 0, 1], atol=1e-12)
    assert held.moment[0] > 0
    with pytest.raises(ValueError, match="exactly one"):
        wall.solve(membrane_force=z)


def test_axes_and_missing_drawing():
    wall = Wall(Sheet(0.1, al, angle=np.pi / 2))
    state = wall.solve(membrane_force=[10, 20, 30], moment=[0, 0, 0])
    np.testing.assert_allclose(state.sheet_stress(axes="material")[0, 0], [200, 100, -300])
    supplied = Section(wall.abd)
    with pytest.raises(MissingFeature):
        supplied.evaluate(strain=np.ones(3), curvature=np.zeros(3)).sheet_stress()


def test_singular_wall():
    only = Wall(Grid(0.25, al, Rib(0.01, 1, angle=0.3)), datum="middle")
    with pytest.raises(ValueError, match="singular"):
        only.solve(membrane_force=[1, 2, 3], moment=[0, 0, 0])
