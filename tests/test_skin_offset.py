"""A flush thicker land keeps both the midsurface offset and its recovery map."""

import numpy as np
import pytest

import tensyl as ts

METAL = ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23e-6)


@pytest.mark.parametrize("offset", [-0.001, 0.001])
def test_shifted_midplane_and_thermal_recovery(offset):
    s = ts.Wall(ts.Sheet(0.004, METAL), offset=offset)
    assert s.datum == "skin" and s.offset == offset
    np.testing.assert_allclose(s.B, offset * s.A, rtol=1e-14)
    np.testing.assert_allclose(s.D, (offset**2 + 0.004**2 / 12) * s.A, rtol=1e-14)
    assert s.thermal is not None
    np.testing.assert_allclose(s.thermal[3:], offset * s.thermal[:3], rtol=1e-14)
    q = s.evaluate(strain=[0, 0, 0], curvature=[1, -0.33, 0])
    for side, delta in [("inward", -0.002), ("outward", 0.002)]:
        np.testing.assert_allclose(
            q.sheet_stress()[0, int(side == "outward")],
            [(offset + delta) * METAL.E, 0, 0],
            rtol=2e-14,
            atol=1e-7,
        )
    shift = s.derivatives()["offset"]
    np.testing.assert_allclose(shift.abd[:3, 3:], s.A, rtol=1e-14)
    np.testing.assert_allclose(shift.abd[3:, 3:], 2 * s.B, rtol=1e-14)
    assert shift.areal_mass == 0 and np.all(shift.faces == 1)
    d = s.derivatives()["skin_thickness"]
    np.testing.assert_allclose(
        d.abd[3:, 3:], (offset**2 + 0.002**2) * METAL.plane_stress_stiffness()
    )
    np.testing.assert_allclose(d.abd[:3, 3:], offset * METAL.plane_stress_stiffness())
    with pytest.raises(ValueError):
        ts.Wall(ts.Sheet(0.004, METAL), offset=np.nan)


def test_sweep_and_sensitivity_hold_the_same_physical_offset():
    pytest.importorskip("numba")
    land = ts.Wall(ts.Sheet(0.004, METAL), offset=-0.001)
    shell = ts.Shell(surface=ts.Cylinder(1, 3), wall=land, elements=32)
    tank = ts.Assembly({"wall": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    p = ts.Probe("wall", "sigma11", u=0.015, fiber="outward")
    case = ts.Case(name="warm", pressure=30000, caps=True, delta_temperature=10)
    h = 2e-7
    trial = tank.sweep({"wall": land.resize(skin_thickness=[0.004 - h, 0.004, 0.004 + h])})
    rows = trial.solve(case, probes={"stress": p}, size=3)
    state = tank.solve(case)
    assert rows["stress"][1] == pytest.approx(p(state), rel=1e-9)
    gradient = state.linearize({"stress": p}).jacobian[0, 0]
    assert gradient == pytest.approx((rows["stress"][2] - rows["stress"][0]) / (2 * h), rel=2e-6)


def test_flush_face_changes_both_gauge_and_eccentricity():
    pytest.importorskip("numba")
    land = ts.Wall(ts.Sheet(0.004, METAL), offset=-0.001)
    shell = ts.Shell(surface=ts.Cylinder(1, 3), wall=land, elements=32)
    tank = ts.Assembly({"wall": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    probes = {
        face: ts.Probe("wall", "sigma11", u=0.015, fiber=face) for face in ("inward", "outward")
    }
    case = ts.Case(name="warm", pressure=30000, caps=True, delta_temperature=10)
    h = 2e-7
    t = land.dimensions["skin_thickness"] + np.array([-h, 0, h])
    drawing = land.resize(offset=0.001 - t / 2, skin_thickness=t)
    rows = tank.sweep({"wall": drawing}).solve(case, probes=probes)
    state = tank.solve(case)
    g = state.linearize(probes)
    assert g.direct[1, 0] == pytest.approx(0.5 * g.direct[1, 1], rel=1e-14)
    assert g.direct[0, 0] != 0
    for name in probes:
        slopes = g.gradient(name)
        assert slopes["wall.skin_thickness"] - 0.5 * slopes["wall.offset"] == pytest.approx(
            (rows[name][2] - rows[name][0]) / (2 * h), rel=3e-6
        )
        for i in (0, 2):
            wall = drawing.take(i)
            assert wall.offset + wall.dimensions["skin_thickness"] / 2 == pytest.approx(0.001)
            r = tank.resize(
                {
                    "wall.skin_thickness": wall.dimensions["skin_thickness"],
                    "wall.offset": wall.offset,
                }
            ).solve(case)
            assert probes[name](r) == pytest.approx(rows[name][i], rel=1e-8)
    mixed = land.resize(offset=[-0.001, 0, 0.001, np.nan], skin_thickness=t[:, None])
    assert mixed.shape == (3, 4)
    table = tank.sweep({"wall": mixed}).candidates()
    assert table["diagnostic"].to_list().count("wall.offset_nonfinite") == 3
