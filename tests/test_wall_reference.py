"""Reproduce the wall answers recorded before replacing the cell and plate APIs."""

import json
from math import prod, sqrt
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

REFERENCE = json.loads((Path(__file__).parent / "data/wall_reference.json").read_text())
CASES = REFERENCE["cases"]
LOAD = REFERENCE["load"]
MATERIALS = {
    name: (ts.OrthotropicPlyMaterial if "E1" in data else ts.IsotropicMaterial)(**data)
    for name, data in REFERENCE["materials"].items()
}


def _metal(layer):
    material = MATERIALS[layer["material"]]
    assert isinstance(material, ts.IsotropicMaterial)
    return material


def _faces(sheet, depth):
    plate = ts.isotropic_plate(_metal(sheet), sheet["thickness"])
    z = (depth + sheet["thickness"]) / 2
    return dict(
        bottom_face=plate, top_face=plate, bottom_face_to_reference=z, top_face_to_reference=-z
    )


def _old_wall(case):
    layers = case["layers"]
    sheets = [s for s in layers if s["kind"] == "sheet"]
    t = sheets[0]["thickness"]
    if len(layers) == 1:
        return ts.Skin(thickness=t, material=_metal(sheets[0]), offset=case["offset"])
    if len(layers) == len(sheets):
        return ts.laminate_plate(
            [ts.Ply(MATERIALS[s["material"]], s["thickness"], s.get("angle", 0)) for s in sheets]
        )
    if layers[1]["kind"] in ("core", "honeycomb"):
        f = _faces(sheets[0], layers[1]["thickness"])
        return ts.superpose_abd_stiffnesses(
            ts.shift_reference_surface(f["bottom_face"], f["bottom_face_to_reference"]),
            ts.shift_reference_surface(f["top_face"], f["top_face_to_reference"]),
        )

    mat = _metal(sheets[0])
    grid = next(s for s in layers if s["kind"] == "grid")
    ribs = grid["ribs"]
    h = grid["height"]
    args = case["legacy"].copy()
    constructor = args.pop("constructor")
    if constructor == "Orthogrid":
        stringers, rings = (ts.Ribs(width=r["width"], pitch=r["pitch"]) for r in ribs)
        return ts.Orthogrid(
            skin_thickness=t,
            total_height=t + h,
            stringers=stringers,
            rings=rings,
            material=mat,
            **args,
        )
    skin = ts.isotropic_plate(mat, t)
    if constructor in ("tee_section", "hat_section"):
        beam = getattr(ts.sections, constructor)(material=mat, **args)
        z = t / 2 + beam.centroid_z
        return ts.stiffener_family_cell(
            skin=skin,
            families=tuple(
                ts.StiffenerFamily(beam.section, r["pitch"], r["angle"], z) for r in ribs
            ),
        )
    blade = ts.blade_section(material=mat, height=h, thickness=ribs[0]["width"]).section
    if constructor == "sandwich_orthogrid_core_cell":
        return ts.sandwich_orthogrid_core_cell(
            **_faces(sheets[0], h), e1_section=blade, e2_section=blade, **args
        )
    z = (t + h) / 2
    if constructor == "equilateral_isogrid_cell":
        return ts.equilateral_isogrid_cell(
            skin=skin, member_section=blade, axial_eccentricity=z, **args
        )
    if constructor == "braced_orthogrid_cell":
        args.update(e2_section=blade, e2_axial_eccentricity=z)
    return getattr(ts.cells, constructor)(
        skin=skin,
        e1_section=blade,
        positive_diagonal_section=blade,
        e1_axial_eccentricity=z,
        diagonal_axial_eccentricity=z,
        **args,
    )


def _assert_close(actual, expected, scale=None):
    expected = np.asarray(expected)
    if scale is None:
        scale = np.max(abs(expected))
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-13 * scale, strict=True)


def _check_properties(abd, mass, thermal, expected):
    # Use sqrt(A D) for coupling so a symmetric stack may cancel to roundoff.
    ref = np.array(expected["abd"])
    a, d = abs(ref[:3, :3]).max(), abs(ref[3:, 3:]).max()
    _assert_close(abd[:3, :3], ref[:3, :3])
    _assert_close(abd[:3, 3:], ref[:3, 3:], sqrt(a * d))
    _assert_close(abd[3:, :3], ref[3:, :3], sqrt(a * d))
    _assert_close(abd[3:, 3:], ref[3:, 3:])
    _assert_close(mass, expected["areal_mass"])
    if expected["thermal"] is None:
        assert thermal is None
    else:
        loads = np.array(expected["thermal"])
        _assert_close(thermal[:3], loads[:3])
        moment_scale = abs(loads[3:]).max() or abs(loads[:3]).max() * sqrt(d / a)
        _assert_close(thermal[3:], loads[3:], moment_scale)


def _check_response(section, expected, mass, grids):
    thermal = None if section.thermal is None else section.thermal.equivalent_load(1)[:6]
    _check_properties(section.abd, mass, thermal, expected)
    if thermal is None:
        with pytest.raises(ValueError, match="expansion"):
            section.solve(**LOAD)
        state = section.solve(**{**LOAD, "delta_temperature": 0.0})
    else:
        state = section.solve(**LOAD)
    _assert_close(state.ply_stress(), expected["sheet_stress"])
    if "rib_stress" in expected:
        recovered = state.recover()
        stress = np.array([recovered.axial_stress(fiber=f) for f in ("inward", "outward")]).T
        if len(grids) > 1:
            # The old tee and hat each have one linear axial stress distribution.
            z = np.cumsum([0.0, *(g["height"] for g in grids)])
            at = np.array([np.interp(z, [0.0, z[-1]], row) for row in stress])
            stress = np.concatenate([at[:, i : i + 2] for i in range(len(grids))])
        _assert_close(stress, expected["rib_stress"])
    if "cell_areal_mass" in expected:
        _assert_close(ts.prepare(section.cell).areal_mass, expected["cell_areal_mass"])


@pytest.mark.parametrize("name", CASES)
def test_wall_reference(name):
    case = CASES[name]
    layers = case["layers"]
    section = ts.prepare(_old_wall(case))
    mass = section.areal_mass
    assert mass is not None
    grids = [layer for layer in layers if layer["kind"] == "grid"]
    if grids and isinstance(section.wall, ts.CanonicalUnitCell):
        # Remove the metal counted twice at a crossing from the additive cell mass.
        union_mass = mass
        for grid in grids:
            fractions = [r["width"] / r["pitch"] for r in grid["ribs"]]
            overlap = sum(fractions) - (1 - prod(1 - f for f in fractions))
            rho = _metal(grid).density
            assert rho is not None
            union_mass -= overlap * grid["height"] * rho
        _assert_close(union_mass, case["union_areal_mass"])
    elif len(layers) == 3 and layers[1]["kind"] in ("core", "honeycomb"):
        core = layers[1]
        density = core.get("density")
        if density is None:
            rho = _metal(core).density
            assert rho is not None
            density = rho * 8 * core["foil"] / (3 * core["cell"])
        mass += density * core["thickness"]
    _check_response(section, case["expected"], mass, grids)


def test_old_honeycomb_carried_in_plane_load():
    case = CASES["honeycomb"]
    sheet, core, _ = case["layers"]
    blade = ts.blade_section(
        material=_metal(core), height=core["thickness"], thickness=core["foil"]
    ).section
    side = core["cell"] / sqrt(3)
    cell = ts.sandwich_hexagonal_core_cell(
        **_faces(sheet, core["thickness"]),
        e2_section=blade,
        diagonal_section=blade,
        e1_half_pitch=core["cell"],
        diagonal_e2_rise=side,
        e2_member_length=side,
    )
    section = ts.prepare(cell)
    _check_response(section, case["legacy_hexagon"], section.areal_mass, [])
    assert section.A[0, 0] > case["expected"]["abd"][0][0]


@pytest.mark.parametrize("name", ["orthogrid_inward", "orthogrid_outward"])
def test_orthogrid_derivatives_at_fixed_web_height(name):
    case = CASES[name]
    slopes = ts.prepare(_old_wall(case)).derivatives()
    expected = case["expected"]["derivatives"]
    height = slopes.pop("total_height")
    assert expected.keys() == slopes.keys() | {"web_height"}
    for dimension, slope in {**slopes, "web_height": height}.items():
        # H = t + h. Increasing t at fixed h moves H by the same amount.
        abd, _, mass, thermal = slope
        if dimension == "skin_thickness":
            assert mass is not None and height.areal_mass is not None
            assert thermal is not None and height.thermal is not None
            abd = abd + height.abd
            mass = mass + height.areal_mass
            thermal = thermal + height.thermal
        _check_properties(abd, mass, thermal, expected[dimension])
