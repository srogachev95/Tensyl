"""Nominal strength at reported locations, independently checked on simple shells."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
pl = pytest.importorskip("polars")
AL = ts.IsotropicMaterial(E=70e9, nu=0.0, density=2700, alpha=23e-6)
GRID = ts.orthogrid(
    skin=0.002,
    total_height=0.018,
    stringers=ts.Rib(width=0.002, pitch=0.08),
    rings=ts.Rib(width=0.002, pitch=0.14),
    side="inward",
    material=AL,
)
T = 0.004
PRESSURE = ts.Case(name="sealed", caps=True, pressure=20000.0)


def barrel(wall, *, clamp=False, elements=20):
    section = wall
    part = ts.Shell(surface=ts.Cylinder(2.0, 4.0), wall=section, elements=elements)
    return ts.Assembly({"wall": part}).prepare(
        start=ts.Edge.clamped() if clamp else ts.Edge(axial=True, circumferential=True),
        end=ts.Edge(),
    )


def test_pressure_and_axial_tension_and_zero_variation():
    model = barrel(ts.Wall(ts.Sheet(T, AL)))
    cases = model.solve_many([PRESSURE, ts.Case(name="pull", axial_force=4e5)], geometry="linear")
    table = ts.strength(cases)
    assert isinstance(table, pl.DataFrame)
    # End thrust and the axial dead force each divided by reference area.
    for name, expected in (("sealed", 20000.0 / T), ("pull", 4e5 / (4 * np.pi * T))):
        rows = table.filter((pl.col("case") == name) & (pl.col("quantity") == "sigma11"))
        assert len(rows) == 4
        np.testing.assert_allclose(rows["value"].to_numpy(), expected, rtol=2e-10)
    replay = cases["pull"].at("wall", u=0.5, theta=[0.0, 2.0])
    np.testing.assert_array_equal(replay.theta, [0.0, 2.0])
    np.testing.assert_array_equal(replay.strain[0], replay.strain[1])
    (res,) = cases["pull"].resolution()
    assert res.participation == 1.0
    assert res.variation is not None and max(res.variation) < 1e-9
    assert res.strain_jump is not None and res.strain_jump < 1e-10
    assert res.p_over_response is None
    with pytest.raises(ValueError, match="unique"):
        ts.strength([cases["pull"], cases["pull"]])
    with pytest.raises(ValueError, match="same assembly"):
        ts.strength([cases["pull"], barrel(GRID).solve(PRESSURE)])
    with pytest.raises(ValueError, match="one or more"):
        ts.strength([])


def test_coupled_replay_from_one_sided_samples_and_rib_fibers():
    model = barrel(GRID, clamp=True)
    r = model.fourier(orders=range(3)).solve(
        ts.Case(name="side", pressure=6000, caps=True),
        loads=[ts.LateralForce(force=35000.0, angle=0.51)],
    )
    grid = r.sample("wall", samples_per_element=5, angles=48)
    assert grid.shape == (20, 5, 48)
    np.testing.assert_array_equal(grid.u[:-1, -1], grid.u[1:, 0])
    np.testing.assert_allclose(grid.displacement[:-1, -1], grid.displacement[1:, 0], atol=1e-16)
    assert np.max(abs(grid.moment[1:, 0] - grid.moment[:-1, -1])) > 1.0e-4
    table = r.strength(samples_per_element=5, angles=48)
    assert set(table["feature"]) == {"section", "member", "layer"}
    assert {"ring", "stringer"} <= set(table["label"])
    for row in table.iter_rows(named=True):
        expected = r.at(row["part"], u=row["u"], theta=row["theta"], side=row["side"])
        quantity = row["quantity"]
        if quantity == "axial_stress":
            value = expected.rib_stress()[row["index"], int(row["fiber"] == "outward")]
            z = row["z"]
            axis = row["index"]
            assert value == pytest.approx(AL.E * expected.strain_at(z)[axis], rel=1e-11)
        elif quantity == "von_mises":
            value = ts.von_mises(expected.sheet_stress()[0, int(row["fiber"] == "outward")])
        elif quantity[0] in "NM":
            kind = expected.membrane_force if quantity[0] == "N" else expected.moment
            value = kind[("11", "22", "12").index(quantity[1:])]
        elif quantity in ("axial_force", "bending_moment", "torque"):
            value = getattr(
                expected.rib_forces(),
                {"axial_force": "axial", "bending_moment": "moment"}.get(quantity, quantity),
            )[row["index"]]
        else:
            stress = expected.sheet_stress()[0, int(row["fiber"] == "outward")]
            if quantity.startswith("principal"):
                value = ts.principal_stresses(stress)[int(quantity.endswith("min"))]
            else:
                value = stress[("sigma11", "sigma22", "tau12").index(quantity)]
        assert row["value"] == pytest.approx(float(value), rel=1e-10, abs=1.0e-8)
    (report,) = r.resolution(samples_per_element=5, angles=48)
    assert report.p_over_response is not None and report.p_over_response[1] > 0
    assert "meridian_pitch_over_strain_length" in report.findings
    assert report.strain_jump is not None and report.strain_jump > 0
    assert set(report.findings) <= set(table["diagnostic"][0].to_list())
    for row in table.iter_rows(named=True):
        assert ("extreme_near_cut" in row["diagnostic"]) == (min(row["x"], 4.0 - row["x"]) <= 0.14)
    with pytest.raises(ValueError, match="angles"):
        r.sample("wall", angles=4)
    with pytest.raises(ValueError, match="three"):
        r.sample("wall", samples_per_element=2)


def test_partial_strength_and_unloaded_field():
    imported = ts.Section(ts.Wall(ts.Sheet(T, AL)).abd)
    model = barrel(imported)
    unloaded = model.solve(ts.Case(name="empty"))
    (report,) = unloaded.resolution()
    assert report.participation == 0.0 and report.variation is None
    assert "response_unresolved" in report.findings
    rows = model.solve(PRESSURE).strength()
    assert set(rows["feature"]) == {"section"}
    assert "skin_stress_unavailable" in rows["diagnostic"][0].to_list()
    assert rows["z"].dtype == pl.Float64 and rows["z"].null_count() == len(rows)


def test_coupled_samples_at_a_sphere_and_continuous_pole_limit():
    part = ts.Shell(surface=ts.Sphere(2.0), wall=ts.Wall(ts.Sheet(T, AL)), elements=32)
    model = ts.Assembly({"sphere": part}).prepare()
    case = replace(PRESSURE, caps=False)
    axis = model.solve(case)
    general = model.fourier(orders=(0, 2)).solve(case)
    grid = general.sample("sphere")
    assert np.all((grid.u > 0) & (grid.u < 1))
    assert grid.theta.max() < np.pi
    check = axis.sample("sphere")
    assert check.u.min() == 0 and check.u.max() == 1
    center = grid[:, 1:-1, 0]
    np.testing.assert_allclose(
        center.strain, axis.at("sphere", u=center.u).strain, rtol=2e-8, atol=1e-12
    )


def test_strain_lengths_on_prescribed_displacement_fields():
    # Prescribe exact kinematics in the trial basis to check the spatial diagnostic.
    model = barrel(GRID, clamp=True, elements=8)
    zero = ts.Case(name="origin")
    axis = model.solve(zero, geometry="linear")
    q = np.zeros_like(axis._q)
    x = model._mesh.nodes[:, 0]
    q[0::6] = 1.0e-4 * x**2
    q[1::6] = 2.0e-4 * x
    (report,) = replace(axis, q=q).resolution()
    # epsilon_11 = 2e-4 x, so the maximum derivative / peak equals 1/L.
    assert report.variation == pytest.approx((1.0 / 4.0, 0.0))
    assert report.p_over_response == pytest.approx((0.14 / 4.0, 0.0))
    assert report.strain_jump == pytest.approx(0.0, abs=1e-13)
    harmonic = model.fourier(orders=[0, 3]).solve(zero, geometry="linear")
    q = np.zeros_like(harmonic._q).reshape(-1, 6, 3)
    q[:, 0, 1] = 1.0e-4
    (report,) = replace(harmonic, q=q.ravel()).resolution(angles=64)
    # u_x = a cos(3 theta) gives pure in-plane shear proportional to sin(3 theta).
    step = 2 * np.pi / (3 * 64)
    assert report.variation == pytest.approx((0.0, np.sin(3 * step) / (2 * step)), abs=1e-11)
    assert report.p_over_response == pytest.approx(
        (0.0, 0.08 * np.sin(3 * step) / (2 * step)), abs=1e-11
    )
    assert "hoop_pitch_over_strain_length" in report.findings


def test_probe_identity_and_feature_requirements():
    solution = barrel(GRID).solve(PRESSURE)
    result = solution.at("wall", u=0.37, theta=0.5)
    for name, value in (
        ("N22", result.membrane_force[1]),
        ("M12", result.moment[2]),
        ("radial", result.radial),
        ("twist12", result.curvature[2]),
    ):
        assert ts.Probe("wall", name, u=0.37, theta=0.5)(solution) == pytest.approx(float(value))
    for name, member, value in (
        ("sigma22", None, result.sheet_stress()[..., -1, -1, :][1]),
        ("von_mises", None, ts.von_mises(result.sheet_stress()[..., -1, -1, :])),
        ("axial_stress", "ring", result.rib_stress()[1, 1]),
    ):
        probe = ts.Probe("wall", name, u=0.37, theta=0.5, member=member, fiber="outward")
        assert probe(solution) == pytest.approx(float(value))
    with pytest.raises(ValueError, match="fiber"):
        ts.Probe("wall", "von_mises", u=0.0)
    with pytest.raises(ValueError, match="member"):
        ts.Probe("wall", "axial_stress", u=0.3, fiber="inward")
    with pytest.raises(ValueError, match="station"):
        ts.Probe("wall", "N11", u=-0.1)
    with pytest.raises(ValueError, match="Unknown quantity"):
        ts.Probe("wall", "stress", u=0.2)


def test_peak_signed_linear_limit_and_angular_sector_replay():
    plate = barrel(ts.Wall(ts.Sheet(T, AL)))
    solution = plate.solve(PRESSURE, geometry="linear")
    # A constant radial motion w gives e=w/R and k=w/R². Minimize
    # (A*e² + D*k²)/2 - p*w, then read the outer-fiber stress at z=t/2.
    radius = 2.0
    expected = (
        PRESSURE.pressure * radius / T * (1 + T / (2 * radius)) / (1 + T**2 / (12 * radius**2))
    )
    assert ts.Peak("wall", "sigma22")(solution) == pytest.approx(expected, rel=1.0e-10)
    land = ts.Land(wall=ts.Wall(ts.Sheet(1.5 * T, AL)), count=4, width=0.4)
    model = barrel(GRID, clamp=True).with_regions({"wall": (land,)}).fourier(orders=[0, 2, 4, 6, 8])
    state = model.solve(
        ts.Case(name="oval"), loads=[ts.RingLoad(at="end", order=2, cosine=(0.0, 200.0, 0.0))]
    )
    envelope = state.strength()
    for region in ("acreage", "land"):
        p = ts.Peak("wall", "sigma11", region=region, criterion="min")
        value, probe = p.find(state)
        assert value < 0.0 and probe.region == region
        assert probe(state) == pytest.approx(value, rel=1.0e-10)
        table = envelope.filter(region=region, quantity="sigma11")
        assert table["value"].min() == pytest.approx(value, rel=1.0e-12)
    absent = ts.Peak("wall", "axial_stress", member="ring", region="land")
    with pytest.raises(ValueError):
        absent(state)
