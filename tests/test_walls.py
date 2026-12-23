"""Independent force, moment, thermal and mass balances for the drawing API."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts
import tensyl.cells as cells

ROOT = Path(__file__).resolve().parents[1]
ZERO = [0, 0, 0]
AL = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6)
GRID = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    stringers=ts.Ribs(width=0.002, pitch=0.1),
    rings=ts.Ribs(width=0.002, pitch=0.15),
    material=AL,
    side="inward",
)


def test_connected_handbook_example():
    runpy.run_path(str(ROOT / "docs/examples/scripts/prepared_wall.py"), run_name="__main__")


@pytest.mark.parametrize("side,sign", [("outward", 1), ("inward", -1)])
def test_integral_grid_and_flat_bay(side, sign):
    wall = replace(GRID, side=side)
    s = ts.prepare(wall, context=ts.ValidityContext(min_radius=3.0, response_length=1.0))
    assert s.validity.p_over_R == pytest.approx(0.15 / 3.0)
    assert s.validity.h_over_R == pytest.approx(0.027 / 3.0)
    # Mill the open rectangle out of the original plate in each bay.
    assert s.areal_mass == pytest.approx(2700 * (0.027 - 0.025 * 0.098 * 0.148 / (0.1 * 0.15)))
    z = sign * 0.0135
    assert wall.eccentricity == pytest.approx(z)
    assert s.reference == "skin_midplane"
    skin = AL.E * 0.002 / (1 - 0.33**2)
    rib = AL.E * 0.002 * 0.025 / 0.1
    assert s.A[0, 0] == pytest.approx(skin + rib)
    assert s.A[1, 1] == pytest.approx(skin + rib * 2 / 3)
    assert s.B[0, 0] == pytest.approx(z * rib)
    assert s.D[0, 0] == pytest.approx(skin * 0.002**2 / 12 + rib * (z * z + 0.025**2 / 12))
    assert s.As is not None
    np.testing.assert_allclose(s.As, np.eye(2) * AL.G * 0.002 * 5 / 6)
    np.testing.assert_allclose(s.abd, s.abd.T, atol=1e-12)
    with pytest.raises(ValueError):
        s.A[0, 0] = 0


def test_independent_cut_equilibrium_and_member_signs():
    section = ts.prepare(GRID)
    free = section.solve(membrane_force=[-1e5, 0, 0], moment=ZERO)
    held = section.solve(membrane_force=[-1e5, 0, 0], curvature=ZERO)
    for result in (free, held):
        ribs = result.recover()
        assert ribs.labels == ("stringer", "ring")
        np.testing.assert_allclose(result.membrane_force, [-1e5, 0, 0], atol=1e-9)
        skin = AL.plane_stress_stiffness()
        pitch = np.array([0.1, 0.15])
        n = (skin @ result.strain)[:2] * 0.002 + ribs.axial_force / pitch
        m = (skin @ result.curvature)[:2] * 0.002**3 / 12 + (
            ribs.bending_moment - 0.0135 * ribs.axial_force
        ) / pitch
        np.testing.assert_allclose(n, [-1e5, 0], atol=1e-9)
        np.testing.assert_allclose(m, result.moment[:2], atol=1e-10)
    np.testing.assert_allclose(free.moment, ZERO, atol=1e-10)
    np.testing.assert_allclose(held.curvature, ZERO, atol=0)
    assert held.moment[0] > 0 and free.curvature[0] < 0
    assert held.recover().axial_force[0] < free.recover().axial_force[0] < 0


def test_many_loads_and_temperatures_share_one_section():
    s = ts.prepare(GRID)
    loads = np.array([-1e5, 0.0, 2e5])[:, None, None] * [1, 0, 0.3]
    dt = np.array([0.0, 45.0, -20.0, 10.0])
    r = s.solve(membrane_force=loads, moment=ZERO, delta_temperature=dt)
    np.testing.assert_allclose(r.membrane_force, np.broadcast_to(loads, (3, 4, 3)), atol=1e-9)
    assert r.recover().axial_force.shape == (3, 4, 2)
    # Same material. Free expansion produces no stresses anywhere.
    np.testing.assert_allclose(r.strain[1], dt[:, None] * 23.0e-6 * [1, 1, 0], atol=1e-15)
    for values in (r.recover().axial_force, r.skin_stress(face="outward")):
        np.testing.assert_allclose(
            values, np.broadcast_to(values[:, 0:1, :], values.shape), atol=2e-7
        )
    back = s.evaluate(strain=r.strain, curvature=r.curvature, delta_temperature=dt)
    np.testing.assert_allclose(back.membrane_force, r.membrane_force, atol=1e-9)
    dt[:] = 0
    loads[:] = 0
    assert r.delta_temperature[0, 1] == 45 and r.membrane_force[0, 0, 0] < 0
    assert not r.moment.flags.writeable
    torque = r.recover().torque
    assert torque is not None and not torque.flags.writeable


def test_skin_outer_fiber_bending_and_imposed_thermal_stress():
    s = ts.prepare(ts.Skin(thickness=0.004, material=AL))
    held = s.evaluate(strain=ZERO, curvature=[1, -AL.nu, 0], delta_temperature=10.0)
    expected = -AL.E * 23.0e-6 * 10.0 / (1 - AL.nu)
    for side, d in [("inward", -0.002), ("outward", 0.002)]:
        np.testing.assert_allclose(
            held.skin_stress(face=side), [expected + AL.E * d, expected, 0.0], atol=1.0e-7
        )
    with pytest.raises(ValueError, match="face"):
        held.skin_stress(face="bottom")
    with pytest.raises(ValueError, match="cell"):
        held.recover()


def test_prepare_every_constructor_preserves_member_information():
    gallery = runpy.run_path(str(ROOT / "docs/examples/scripts/pattern_gallery.py"))
    examples = {p.slug: (p.constructor, p.cell) for p in gallery["build_patterns"]()}
    skin = ts.isotropic_plate(AL, 0.002)
    beam = ts.blade_section(material=AL, height=0.025, thickness=0.002).section
    examples["family"] = (
        "stiffener_family_cell",
        ts.stiffener_family_cell(
            skin=skin, families=(ts.StiffenerFamily(beam, 0.10, 0.0, 0.0135),)
        ),
    )
    for y in (0.10, 0.05):
        examples[str(y)] = (
            "graph_unit_cell",
            ts.graph_unit_cell(
                area=0.2 * 0.1,
                skin=skin,
                nodes=tuple(ts.CellNode(x, v) for v in (0.0, y) for x in (0.0, 0.1)),
                edges=(ts.CellEdge(0, 1, beam, 0.0135), ts.CellEdge(2, 3, beam, 0.0135)),
                repeat_vectors=(ts.CellVector(0.1, 0.0), ts.CellVector(0.0, 0.2)),
            ),
        )
    assert {key for key, _ in examples.values()} == {
        k for k in cells.__all__ if k.endswith("_cell")
    }
    eta = np.array([0.001, 0.0002, -0.003, 0.001, 0.003, -0.005, 0.0, 0.0])
    for _, cell in examples.values():
        s = ts.prepare(cell)
        r = s.evaluate(strain=eta[:3], curvature=eta[3:6]).recover()
        for attr in (
            "axial_force",
            "in_plane_shear_force",
            "transverse_shear_force",
            "bending_moment",
            "torque",
        ):
            np.testing.assert_allclose(
                getattr(r, attr),
                [getattr(m, attr) for m in ts.member_loads(cell, eta)],
                rtol=1.0e-12,
                atol=1.0e-9,
            )
    a = ts.prepare(examples["0.1"][1])
    b = ts.prepare(examples["0.05"][1])
    np.testing.assert_array_equal(a.abd, b.abd)
    assert a.cell is not None and b.cell is not None and a.cell.geometry != b.cell.geometry


def test_shifted_import_and_missing_information():
    skin = ts.isotropic_plate(AL, 0.002)
    moved = ts.prepare(ts.shift_reference_surface(skin, 0.01))
    assert moved.capabilities == ("membrane", "bending", "shear_stiffness")
    r = moved.evaluate(strain=[0.01, 0, 0], curvature=[1, 0, 0])
    np.testing.assert_allclose(r.membrane_force, ZERO, atol=1.0e-9)
    np.testing.assert_allclose(r.moment, skin.D[:, 0], rtol=1.0e-12, atol=1.0e-10)
    with pytest.raises(ValueError, match="physical"):
        r.skin_stress(face="outward")
    with pytest.raises(ValueError, match="thermal expansion"):
        moved.solve(membrane_force=ZERO, moment=ZERO, delta_temperature=1)
    assert ts.prepare(replace(GRID, material=replace(AL, density=None))).areal_mass is None


def test_ambiguous_or_nonphysical_input_fails_early():
    s = ts.prepare(GRID)
    for inputs in ({}, {"moment": ZERO, "curvature": ZERO}):
        with pytest.raises(ValueError, match="exactly one"):
            s.solve(membrane_force=ZERO, **inputs)
    with pytest.raises(ValueError, match="total_height"):
        replace(GRID, total_height=0.002)
    with pytest.raises(ValueError, match="pitch"):
        ts.Ribs(width=0.01, pitch=0.01)
    with pytest.raises(ValueError, match="finite"):
        s.solve(membrane_force=[np.nan, 0, 0], moment=ZERO)
    with pytest.raises(ValueError, match="11, 22"):
        s.evaluate(strain=[1.0, 2.0], curvature=ZERO)
    with pytest.raises(ValueError, match="broadcast"):
        s.evaluate(strain=np.zeros((2, 3)), curvature=np.zeros((4, 3)))
