"""Checks on the drawing, independent of the shell solver."""

from math import pi

import numpy as np
import pytest

from tensyl import IsotropicMaterial
from tensyl.wall import Grid, Rib, Section, Sheet, Wall, isogrid, layup, orthogrid
from tests.test_wall_reference import CASES, MATERIALS, _check_properties

al = MATERIALS["al"]
web = Grid(0.5, al, Rib(0.08, 4), Rib(0.12, 6, angle=pi / 2))
skin = Sheet(0.1, al)


def layer(row):
    args = row.copy()
    kind = args.pop("kind")
    if "material" in args:
        args["material"] = MATERIALS[args["material"]]
    if kind == "sheet":
        return Sheet(**args)
    if kind == "grid":
        return Grid(
            args.pop("height"), args.pop("material"), *(Rib(**r) for r in args.pop("ribs")), **args
        )
    from tensyl.wall.layers import Core

    return Core.honeycomb(**args) if kind == "honeycomb" else Core(**args)


def draw(name):
    case = CASES[name]
    return Wall(
        *(layer(row) for row in case["layers"]),
        offset=case.get("offset", 0.0),
        datum=case.get("datum", "skin"),
    )


def check(wall, name):
    case = CASES[name]
    expected = case["expected"].copy()
    if "union_areal_mass" in case:
        expected["areal_mass"] = case["union_areal_mass"]
    _check_properties(wall.abd, wall.areal_mass, wall.thermal, expected)


@pytest.mark.parametrize("name", CASES)
def test_wall_matches_the_reference(name):
    check(draw(name), name)


def test_tee_is_a_web_and_a_flange():
    assert isinstance(al, IsotropicMaterial)
    flange = Grid(
        0.06, al, *(Rib(0.7, 4, angle=a, GJ=al.G * 0.7 * 0.06**3 / 3) for a in (0, pi / 2))
    )
    body = Grid(0.5, al, Rib(0.08, 4), Rib(0.08, 4, angle=pi / 2))
    check(Wall(skin, body, flange), "tee")


def test_splitting_a_layer_changes_nothing():
    wall = Wall(skin, web)
    split = Wall(
        Sheet(0.1 / 3, al),
        Sheet(0.2 / 3, al),
        Grid(0.5 / 3, al, *web.ribs),
        Grid(1 / 3, al, *web.ribs),
    )
    np.testing.assert_allclose(split.abd, wall.abd, atol=1e-10)
    np.testing.assert_allclose(split.thermal, wall.thermal, atol=1e-12)
    assert split.areal_mass == pytest.approx(wall.areal_mass)


def test_rotating_every_layer_rotates_the_wall():
    def wall(a):
        return Wall(
            Sheet(0.1, MATERIALS["heated_ply"], angle=a), Grid(0.4, al, Rib(0.1, 4, angle=a + 0.3))
        )

    a = 0.63
    c, s = np.cos(a), np.sin(a)
    transform = np.array(
        [[c * c, s * s, s * c], [s * s, c * c, -s * c], [-2 * s * c, 2 * s * c, c * c - s * s]]
    )
    rot = np.kron(np.eye(2), transform)
    np.testing.assert_allclose(wall(a).abd, rot.T @ wall(0).abd @ rot, rtol=1e-13)
    np.testing.assert_allclose(wall(a).thermal, rot.T @ wall(0).thermal, rtol=1e-13)


def test_moving_the_datum_is_the_parallel_axis_rule():
    a, b = Wall(web, skin), Wall(web, skin, datum="outer", offset=0.22)
    z = 0.22 - 0.05
    np.testing.assert_allclose(b.B, a.B + z * a.A)
    np.testing.assert_allclose(b.D, a.D + 2 * z * a.B + z**2 * a.A)
    np.testing.assert_allclose(b.faces, [-0.38, 0.12, 0.22])
    assert b.height == pytest.approx(0.6)


def test_mass_counts_a_crossing_once():
    assert al.density is not None
    wall = orthogrid(
        skin=0.1,
        total_height=0.6,
        stringers=Rib(0.08, 4),
        rings=Rib(0.12, 6),
        material=al,
        side="inward",
    )
    check(wall, "orthogrid_inward")
    assert wall.areal_mass == pytest.approx(al.density * (0.6 - 0.5 * 3.92 * 5.88 / 24))
    np.testing.assert_equal(wall.pitch, [6.0, 4.0])
    check(
        isogrid(skin=0.1, total_height=0.6, width=0.08, side_length=5, material=al, side="outward"),
        "isogrid",
    )


def test_separated_sheets_need_a_datum():
    with pytest.raises(ValueError, match="inner.*middle.*outer"):
        Wall(skin, web, skin)


@pytest.mark.parametrize("width", [0, 4, 5, np.nan])
def test_rib_must_be_narrower_than_its_pitch(width):
    with pytest.raises(ValueError, match="width"):
        Wall(skin, Grid(0.5, al, Rib(width, 4)))


def test_layup_and_supplied_numbers():
    wall = Wall(*layup(MATERIALS["ply"], 0.01, "[0/45/90]s"))
    section = Section(wall.abd, areal_mass=wall.areal_mass)
    np.testing.assert_allclose(section.B, 0, atol=1e-10)
    assert section.thermal is None and section.pitch is None
    assert not section.abd.flags.writeable
    with pytest.raises(ValueError, match="symmetric"):
        Section(np.tril(wall.abd))
