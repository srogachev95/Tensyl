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
    assert not r.recover().torque.flags.writeable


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
    moved = ts.prepare(ts.ABDStiffness.from_tangent(ts.shift_reference_surface(skin, 0.01).C8))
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


def test_axial_stress_at_member_faces_and_thermal_offset():
    wall = ts.prepare(GRID)
    assert "member_stress" in wall.capabilities
    state = wall.evaluate(
        strain=[[0, 0, 0], [0.00015, 0.0001, -0.001]],
        curvature=[0.003, -0.01, 0.002],
        delta_temperature=[0.0, 50.0],
    )
    r = state.recover()
    for fiber, z in [("inward", -0.026), ("centroid", -0.0135), ("outward", -0.001)]:
        # With inward blades the inward fiber is the tip and the
        # outward fiber is the root at the negative skin face.
        expected = AL.E * (
            state.strain[:, :2]
            + z * state.curvature[:, :2]
            - state.delta_temperature[:, None] * 23.0e-6
        )
        np.testing.assert_allclose(r.axial_stress(fiber=fiber), expected, rtol=1.0e-12)
        np.testing.assert_allclose(r.axial_stress(fiber=fiber, member="stringer"), expected[:, 0])
        np.testing.assert_allclose(r.axial_stress(fiber=fiber, member=1), expected[:, 1])
        assert not r.axial_stress(fiber=fiber).flags.writeable
    split = state.load_split()
    n = (
        (state.strain - state.delta_temperature[:, None] * 23.0e-6 * [1, 1, 0])
        @ AL.plane_stress_stiffness()
        * 0.002
    )
    np.testing.assert_allclose(split.skin[:, :3], n, atol=1.0e-8)
    np.testing.assert_allclose(split.members[:, 0, 0], r.axial_force[:, 0] / 0.1)
    np.testing.assert_allclose(
        split.members[:, 1, 4], (r.bending_moment[:, 1] - 0.0135 * r.axial_force[:, 1]) / 0.15
    )


def test_oblique_strain_and_load_split_for_every_named_pattern():
    gallery = runpy.run_path(str(ROOT / "docs/examples/scripts/pattern_gallery.py"))
    # Include engineering in-plane shear and twist. Independently project
    # the tensor onto the member axis and integrate the original skin.
    for pattern in gallery["build_patterns"]():
        cell = pattern.cell
        s = ts.prepare(cell)
        eta = np.array(
            [[0.002, 0.01, 0.01, 0.1, -0.1, 0.03], [0.0002, 0.0001, -0.0007, -0.01, 0.005, -0.01]]
        )
        state = s.evaluate(strain=eta[:, :3], curvature=eta[:, 3:])
        split = state.load_split()
        assert s.layers
        np.testing.assert_allclose(integrated_faces(state), split.skin, rtol=1e-11, atol=3e-9)
        stress = state.recover().axial_stress()
        for i, m in enumerate(cell.members):
            angle = m.angle_rad
            c = np.cos(angle)
            d = np.sin(angle)
            extension = state.strain_at(m.axial_eccentricity) @ np.array([c * c, d * d, c * d])
            profile = m.section.profile
            assert profile is not None
            np.testing.assert_allclose(
                stress[..., i], extension * m.section.EA / profile.area, rtol=2.0e-12, atol=1.0e-6
            )
        np.testing.assert_allclose(
            split.skin, eta @ cell.skin.C8[:6, :6], rtol=1.0e-11, atol=3.0e-9
        )
        np.testing.assert_allclose(
            split.total, np.c_[state.membrane_force, state.moment], atol=3.0e-9
        )


def test_flange_thickness_and_incomplete_members():
    tee = ts.tee_section(
        material=AL,
        web_height=0.025,
        web_thickness=0.002,
        flange_width=0.012,
        flange_thickness=0.003,
    )
    p = tee.section.profile
    assert p is not None
    assert p.z_min == -tee.centroid_z
    assert p.z_max == pytest.approx(0.028 - tee.centroid_z)
    with pytest.raises(ValueError, match="moduli"):
        replace(tee.section, profile=replace(p, Iy=p.Iy * 0.5))
    with pytest.raises(ValueError, match="straddle"):
        replace(p, z_min=0.01)
    only_stiffness = replace(tee.section, profile=None)
    cell = ts.stiffener_family_cell(
        skin=ts.isotropic_plate(AL, 0.002),
        families=(
            ts.StiffenerFamily(only_stiffness, 0.1, 0.0, 0.02, label="rib"),
            ts.StiffenerFamily(tee.section, 0.1, 1.0, 0.02, label="rib"),
        ),
    )
    section = ts.prepare(cell)
    assert "member_stress" not in section.capabilities
    r = section.evaluate(strain=[0.001, 0.001, 0.0], curvature=ZERO).recover()
    with pytest.raises(ValueError, match="BeamProfile"):
        r.axial_stress()
    with pytest.raises(ValueError, match="index"):
        r.axial_stress(member="rib")
    assert r.axial_stress(member=1) == pytest.approx(0.001 * AL.E)


def integrated_faces(state):
    """Simpson integration through the actual layers, retaining gaps."""
    result = np.zeros((*state.shape, 6))
    faces = state.ply_stress()
    for i, layer in enumerate(state.section.layers):
        a, b = layer.inward, layer.outward
        left, right = faces[..., i, 0, :], faces[..., i, 1, :]
        mid = (left + right) / 2
        result[..., :3] += (b - a) / 6 * (left + 4 * mid + right)
        result[..., 3:] += (b - a) / 6 * (a * left + 2 * (a + b) * mid + b * right)
    return result


def test_material_axes_thermal_and_unequal_layers_at_an_offset():
    from tensyl.core.rotations import engineering_strain_transform, rotate_abd_stiffness

    ply = ts.OrthotropicPlyMaterial(130e9, 9e9, 4e9, 0.25, 5e9, 4e9, alpha1=1e-6, alpha2=22e-6)
    plies = [ts.Ply.from_degrees(ply, 0.002, 45, "bias"), ts.Ply(AL, 0.003)]
    skin = ts.laminate_plate(plies)
    wall = ts.prepare(skin)
    assert wall.thermal is not None
    np.testing.assert_allclose(
        wall.thermal.equivalent_load(1),
        ts.laminate_thermal_resultants(plies).equivalent_load(1),
        atol=2e-14,
    )
    strain = np.array([[0.001, 0, 0.0003], [-0.002, 0.001, 0.0008]])
    curvature = np.array([0.03, -0.05, 0.02])
    temp = [0, -20]
    state = wall.evaluate(strain=strain, curvature=curvature, delta_temperature=temp)
    assert state.ply_stress().shape == (2, 2, 2, 3)
    assert wall.layers[0].ply.label == "bias"
    # Independent 45 degree change of basis with the traction tensor.
    x, y, xy = state.ply_stress()[:, 0].T
    expected = np.stack(((x + y) / 2 + xy, (x + y) / 2 - xy, (y - x) / 2)).T
    np.testing.assert_allclose(state.ply_stress(axes="material")[:, 0], expected, rtol=5e-14)
    for j, face in ((0, "inward"), (-1, "outward")):
        np.testing.assert_allclose(state.skin_stress(face=face), state.ply_stress()[:, j, j, :])
    angle = 0.32
    shift = -0.02
    moved = ts.prepare(rotate_abd_stiffness(ts.shift_reference_surface(skin, shift), angle))
    T = engineering_strain_transform(angle)
    result = moved.evaluate(
        strain=(strain + shift * curvature) @ T.T, curvature=T @ curvature, delta_temperature=temp
    )
    np.testing.assert_allclose(
        result.ply_stress(axes="material"), state.ply_stress(axes="material"), rtol=5e-13
    )
    np.testing.assert_allclose(
        integrated_faces(result), np.c_[result.membrane_force, result.moment], rtol=1e-12
    )


def test_unknown_layups_and_thermal_coefficients_do_not_produce_false_face_stress():
    known = ts.isotropic_plate(AL, 0.005)
    stacked = ts.superpose_abd_stiffnesses(known, known)
    assert not ts.prepare(stacked).layers
    with pytest.raises(ValueError, match="do not reproduce"):
        ts.prepare(replace(known, A=known.A * 1.1))
    with pytest.raises(ValueError, match="disagree"):
        ts.prepare(known, thermal=ts.ThermalResultants(np.zeros(3), np.zeros(3)))
    unknown = ts.isotropic_plate(replace(AL, alpha=None), 0.005)
    state = ts.prepare(unknown, thermal=ts.ThermalResultants(np.ones(3), np.zeros(3))).evaluate(
        strain=ZERO, curvature=ZERO, delta_temperature=1.0
    )
    with pytest.raises(ValueError, match="every ply"):
        state.ply_stress()
    with pytest.raises(ValueError, match="axes"):
        state.ply_stress(axes="xyz")


def test_plane_stress_invariants_and_in_plane_ordering():
    stress = np.array([[10.0, 0.0, 0.0], [-4.0, -4.0, 0.0], [0.0, 0.0, -3.0], [2.0, -3.0, 4.0]])
    np.testing.assert_allclose(ts.von_mises(stress), [10.0, 4.0, 3 * np.sqrt(3), np.sqrt(67)])
    for sample, pair in zip(stress, ts.principal_stresses(stress), strict=True):
        a, b, t = sample
        eigen = np.linalg.eigvalsh([[a, t], [t, b]])
        np.testing.assert_allclose(pair, eigen[::-1], atol=1e-14)
    assert ts.von_mises(stress[0]).shape == ()


def test_laminated_skin_uses_the_same_ply_datum_and_thermal_state():
    plies = [
        ts.Ply(AL, 0.001),
        ts.Ply(ts.IsotropicMaterial(50e9, 0.28, alpha=17e-6, density=1500), 0.002),
    ]
    skin = ts.Skin.laminate(iter(plies), offset=-0.0015)
    assert skin.thickness == pytest.approx(0.003)
    direct = ts.prepare(skin)
    ref = ts.prepare(ts.shift_reference_surface(ts.laminate_plate(plies), 0.0015))
    np.testing.assert_allclose(direct.abd, ref.abd)
    assert direct.areal_mass == ref.areal_mass

    def stress(section):
        return section.evaluate(
            strain=[0.0, 0.0, 0.0], curvature=[0.1, 0.01, 0.0], delta_temperature=10.0
        ).ply_stress()

    np.testing.assert_allclose(stress(direct), stress(ref))
    with pytest.raises(ValueError, match="SectionSweep"):
        ts.SkinSweep(skin, thickness=[0.002])
    with pytest.raises(ValueError, match="Ply"):
        ts.Skin.laminate([])


def test_cell_reports_the_member_mass_basis():
    result = ts.EnergyHomogenizer().compute(GRID.unit_cell())
    assert any("mass is additive" in message for message in result.assumptions)
    section = ts.prepare(GRID)
    assert result.stiffness.areal_mass is not None and section.areal_mass is not None
    assert result.stiffness.areal_mass > section.areal_mass
    assert not any("mass is additive" in message for message in section.assumptions)
