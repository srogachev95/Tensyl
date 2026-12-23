"""Cut equilibrium, strain energy and independent geometric limits for the periodic cell."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("scipy")
ROOT = Path(__file__).resolve().parents[1]
ZERO = [0.0, 0.0, 0.0]
WALL = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    stringers=ts.Ribs(width=0.002, pitch=0.100),
    rings=ts.Ribs(width=0.002, pitch=0.150),
    material=ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23e-6),
    side="inward",
)


@pytest.fixture(scope="module")
def section():
    return ts.prepare(WALL, model="periodic", context=ts.ValidityContext(min_radius=3.0))


def test_separation_of_physical_and_inferred_quantities(section):
    assert section.As is None
    assert section.areal_mass == ts.prepare(WALL).areal_mass
    assert section.cell_residual < 1e-11
    assert section.validity.p_over_R == pytest.approx(0.15 / 3)
    assert "plate_stress" in section.capabilities
    assert not section.abd.flags.writeable
    assert np.linalg.eigvalsh(section.abd)[0] > 0


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_actual_cuts_and_integrated_work(side):
    wall = replace(WALL, side=side)
    s = ts.prepare(wall, model="periodic")
    # Mixed shear, bending, twist, load and temperature. Check the physical
    # force and moment cut in both directions, including the web offsets.
    state = s.evaluate(
        strain=[0.001, 0.0002, 0.0004],
        curvature=[[0.02, 0.1, 0.3], [-0.05, -0.02, 0.23]],
        delta_temperature=[10, -5],
    )
    ribs = state.recover()
    assert ribs.torque is None and ribs.in_plane_shear_force is None
    q = wall.material.plane_stress_stiffness()
    em = state.strain - state.delta_temperature[:, None] * 23e-6 * [1, 1, 0]
    pitch = np.array([0.1, 0.15])
    n = (em @ q.T)[:, :2] * 0.002 + ribs.axial_force / pitch
    m = (state.curvature @ q.T)[:, :2] * 0.002**3 / 12 + (
        ribs.bending_moment + wall.eccentricity * ribs.axial_force
    ) / pitch
    np.testing.assert_allclose(n, state.membrane_force[:, :2], rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(m, state.moment[:, :2], rtol=1e-10, atol=1e-7)
    # Integrate sigma : epsilon by Simpson's rule through each plate. This
    # independently checks the summed shear and twisting work of all plates.
    work = np.zeros(2)
    for name, area in [("skin", 0.1 * 0.15), ("stringer", 0.15 * 0.025), ("ring", 0.1 * 0.025)]:
        for offset, factor in [(-0.001, 1), (0, 4), (0.001, 1)]:
            result = state.plate_stress(name, offset=offset)
            assert result.stress.shape == (2, len(result.a), 3)
            assert result.weights.sum() == pytest.approx(area)
            assert not result.stress.flags.writeable
            stress = result.stress
            work += (
                np.sum((stress @ np.linalg.inv(q)) * stress, axis=-1)
                @ result.weights
                * factor
                * 0.002
                / 6
            )
            if name == "skin" and offset:
                avg = (result.weights @ stress) / area
                face = "inward" if offset < 0 else "outward"
                np.testing.assert_allclose(avg, state.skin_stress(face=face), rtol=1e-11)
            if name != "skin" and not offset:
                assert np.min(result.b) > 0.001 and np.max(result.b) < 0.026
                assert np.ptp(stress[0, :, 0]) > 0
    np.testing.assert_allclose(
        work / 0.015,
        np.sum(em * state.membrane_force + state.curvature * state.moment, axis=-1),
        rtol=1e-10,
    )


def test_sign_units_temperature_and_refinement(section):
    moved = ts.prepare(replace(WALL, side="outward"), model="periodic")
    sign = np.array([1, 1, 1, -1, -1, -1])
    np.testing.assert_allclose(moved.abd, section.abd * np.outer(sign, sign), atol=1e-9)
    # Switch metres to millimetres at fixed force. A scales as 1/L, B
    # as force and D as force times length.
    other = replace(
        WALL,
        skin_thickness=2.0,
        total_height=27.0,
        stringers=ts.Ribs(width=2.0, pitch=100.0),
        rings=ts.Ribs(width=2.0, pitch=150.0),
        material=ts.IsotropicMaterial(70e3, 0.33),
    )
    scaled = ts.prepare(other, model="periodic")
    factor = np.array([1.0, 1.0, 1.0, 1000.0, 1000.0, 1000.0])
    np.testing.assert_allclose(
        scaled.abd, section.abd * np.outer(factor, factor) / 1000, atol=1e-5, rtol=1e-8
    )
    free = section.solve(membrane_force=ZERO, moment=ZERO, delta_temperature=[-20, 100])
    for plate in ("skin", "stringer", "ring"):
        np.testing.assert_allclose(free.plate_stress(plate).stress, 0.0, atol=1e-5)
    fine = ts.prepare(WALL, model="periodic", spans=(20, 12, 6))
    for s in (section, fine):
        held = s.solve(membrane_force=[-100000, 0, 0], curvature=ZERO)
        free = s.solve(membrane_force=[-100000, 0, 0], moment=ZERO)
        assert held.recover().axial_force[0] == pytest.approx(-1982.0, rel=0.001)
        assert free.recover().axial_force[0] == pytest.approx(-536.5, rel=0.001)
    # The maximum change is A66 at 0.227%. The next doubling changes
    # A66 by 0.054% (see handbook). This bound covers this drawing only.
    np.testing.assert_allclose(fine.abd.diagonal(), section.abd.diagonal(), rtol=0.0025)


def test_reject_missing_data_and_misleading_requests(section):
    with pytest.raises(ValueError, match="spans"):
        ts.prepare(WALL, model="periodic", spans=(3, 0, 1))
    with pytest.raises(ValueError, match="periodic"):
        ts.prepare(WALL, spans=(3, 2, 1))
    with pytest.raises(ValueError, match="Orthogrid"):
        ts.prepare(WALL.unit_cell(), model="periodic")
    with pytest.raises(ValueError, match="periodic"):
        ts.prepare(WALL).evaluate(strain=ZERO, curvature=ZERO).plate_stress("skin")
    state = section.evaluate(strain=ZERO, curvature=ZERO)
    with pytest.raises(ValueError, match="outside"):
        state.plate_stress("stringer", offset=0.002)
    with pytest.raises(ValueError, match="ring"):
        state.plate_stress("flange")


def test_handbook():
    runpy.run_path(str(ROOT / "docs/examples/scripts/periodic_wall.py"), run_name="__main__")


def test_periodic_wall_under_closed_end_pressure(section):
    pytest.importorskip("jax")
    shell = ts.Shell(surface=ts.Cylinder(3.0, 10.0), section=section, elements=32)
    model = ts.Assembly({"barrel": shell}).prepare(start=ts.Edge(), end=ts.Edge())
    state = model.solve(ts.Case(name="sealed", pressure=10000.0, caps=True)).at(
        "barrel", u=[0.2, 0.5, 0.8]
    )
    assert state.plate_stress("stringer").stress.shape[0] == 3
    assert state.recover().axial_force.shape == (3, 2)
    # A horizontal cut carries the end thrust through the deformed barrel.
    np.testing.assert_allclose(
        state.membrane_force[:, 0] * (1 + state.axial[1] / 5),
        10000 * (3 + state.radial) ** 2 / 6,
        rtol=2e-4,
    )


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_bay_force_resultant_work_and_thermal_superposition(side):
    wall = replace(WALL, side=side)
    s = ts.prepare(wall, model="periodic", stringer_pressure_share=0.5)
    pressure = np.array([-1e5, 0.0, 1e5])
    held = s.evaluate(strain=ZERO, curvature=ZERO, bay_pressure=pressure)
    np.testing.assert_allclose(held.bay_deflection, pressure * 1.381305816e-9, rtol=1.0e-7)
    ribs = held.recover()
    np.testing.assert_allclose(
        held.membrane_force[:, :2], ribs.axial_force / [0.1, 0.15], atol=1e-7
    )
    np.testing.assert_allclose(
        held.moment[:, :2],
        (ribs.bending_moment + wall.eccentricity * ribs.axial_force) / [0.1, 0.15],
        atol=1e-7,
    )
    # Maxwell reciprocity between the six boundary actions and normal pressure.
    eta = np.array([-0.002, 0.003, 0.004, 0.02, -0.03, 0.08])
    mixed = s.evaluate(strain=eta[:3], curvature=eta[3:])
    work = np.r_[held.membrane_force[-1], held.moment[-1]] @ eta
    assert work == pytest.approx(-mixed.bay_deflection * 1e5, rel=1e-10)
    r = s.solve(
        membrane_force=held.membrane_force,
        moment=held.moment,
        delta_temperature=[[0], [10]],
        bay_pressure=pressure,
    )
    assert r.bay_deflection.shape == (2, 3)
    for i in (0, 1):
        np.testing.assert_allclose(
            r.plate_stress("skin", offset=0.001).stress[i],
            held.plate_stress("skin", offset=0.001).stress,
            atol=2e-6,
        )


def test_pressure_reaction_limit_is_the_clamped_strip():
    # In the zero ring-width limit all load travels between parallel
    # stringers. By reflection the slope vanishes on either side. Integrate
    # D w''''=p with w=w'=0 at both ends to find the mean and peak stress.
    t, b, p = 0.002, 0.1, 1e5
    D = 70e9 * t**3 / (12 * (1 - 0.33**2))
    expected = p * b**4 / (720 * D)
    errors = []
    for width in (2e-6, 2e-7):
        wall = replace(WALL, rings=ts.Ribs(width=width, pitch=0.15))
        s = ts.prepare(wall, model="periodic", stringer_pressure_share=1.0, spans=(10, 16, 4))
        r = s.evaluate(strain=ZERO, curvature=ZERO, bay_pressure=p)
        errors.append(abs(r.bay_deflection / expected - 1))
        surface = r.plate_stress("skin", offset=t / 2)
        # The nearest Gauss station is just inside the clamped edge.
        assert np.min(surface.stress[:, 1]) == pytest.approx(-p * b**2 / (2 * t**2), rel=0.03)
    # Finite ring stiffness accounts for most of the remaining difference.
    assert errors[1] < 0.003 and errors[1] < errors[0] / 8


def test_bay_transfer_is_explicit_and_passes_through_the_shell(section):
    with pytest.raises(ValueError, match="stringer_pressure_share"):
        section.evaluate(strain=ZERO, curvature=ZERO, bay_pressure=1)
    with pytest.raises(ValueError, match="fraction"):
        ts.prepare(WALL, model="periodic", stringer_pressure_share=1.1)
    pytest.importorskip("jax")
    s = ts.prepare(WALL, model="periodic", stringer_pressure_share=0.6)
    model = ts.Assembly(
        {"wall": ts.Shell(surface=ts.Cylinder(3.0, 10.0), section=s, elements=48)}
    ).prepare(start=ts.Edge(), end=ts.Edge())
    r = model.solve(ts.Case(name="fluid", pressure=1e4, caps=True), geometry="linear").at(
        "wall", u=0.5
    )
    assert r.bay_pressure == 1e4
    assert r.bay_deflection > 0
    # The global pressure still contributes exactly one end thrust.
    np.testing.assert_allclose(r.membrane_force[0], 1.5e4, rtol=1e-9)
