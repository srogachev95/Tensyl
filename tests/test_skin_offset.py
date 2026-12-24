"""A flush thicker land keeps both the midsurface offset and its recovery map."""

import numpy as np
import pytest

import tensyl as ts

METAL = ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23e-6)


@pytest.mark.parametrize("offset", [-0.001, 0.001])
def test_shifted_midplane_and_thermal_recovery(offset):
    s = ts.prepare(ts.Skin(thickness=0.004, offset=offset, material=METAL))
    assert s.reference == "offset_skin"
    np.testing.assert_allclose(s.B, offset * s.A, rtol=1e-14)
    np.testing.assert_allclose(s.D, (offset**2 + 0.004**2 / 12) * s.A, rtol=1e-14)
    assert s.thermal is not None
    np.testing.assert_allclose(s.thermal.M_T, offset * s.thermal.N_T, rtol=1e-14)
    q = s.evaluate(strain=[0, 0, 0], curvature=[1, -0.33, 0])
    for side, delta in [("inward", -0.002), ("outward", 0.002)]:
        np.testing.assert_allclose(
            q.skin_stress(face=side), [(offset + delta) * METAL.E, 0, 0], rtol=2e-14, atol=1e-7
        )
    d = s.derivatives()["thickness"]
    np.testing.assert_allclose(
        d.abd[3:, 3:], (offset**2 + 0.002**2) * METAL.plane_stress_stiffness()
    )
    np.testing.assert_allclose(d.abd[:3, 3:], offset * METAL.plane_stress_stiffness())
    with pytest.raises(ValueError):
        ts.Skin(thickness=0.004, offset=np.nan, material=METAL)


def test_sweep_and_sensitivity_hold_the_same_physical_offset():
    pytest.importorskip("jax")
    land = ts.Skin(thickness=0.004, offset=-0.001, material=METAL)
    shell = ts.Shell(surface=ts.Cylinder(1, 3), section=ts.prepare(land), elements=32)
    tank = ts.Assembly({"wall": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    p = ts.Probe("wall", "sigma11", u=0.015, fiber="outward")
    case = ts.Case(name="warm", pressure=30000, caps=True, delta_temperature=10)
    h = 2e-7
    trial = tank.designs({"wall": ts.SkinSweep(land, thickness=[0.004 - h, 0.004, 0.004 + h])})
    rows = trial.solve(case, probes={"stress": p}, size=3)
    state = tank.solve(case)
    assert rows["stress"][1] == pytest.approx(p(state), rel=1e-9)
    gradient = state.linearize({"stress": p}).jacobian[0, 0]
    assert gradient == pytest.approx((rows["stress"][2] - rows["stress"][0]) / (2 * h), rel=2e-6)
