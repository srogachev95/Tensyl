"""Independent geometry checks for replacing acreage by angular lands."""

import numpy as np
import pytest

import tensyl as ts

m = ts.IsotropicMaterial(70e9, 0.3, density=2700, alpha=23e-6)
sheet = ts.prepare(ts.Skin(thickness=0.002, material=m))
weld = ts.prepare(ts.Skin(thickness=0.004, material=m, offset=-0.001))
land = ts.Land(section=weld, count=10, width=0.075)


def test_fixed_width_area_mass_clocking_and_broadcast():
    cone = ts.Shell(surface=ts.ConicalFrustum(1, 2, 3), section=sheet)
    area = 0.75 * np.sqrt(10)
    assert land.area(cone) == pytest.approx(area)
    assert land.mass(cone) == pytest.approx(2700 * (cone.area * 0.002 + area * 0.002))
    assert land.period == pytest.approx(np.pi / 5)
    np.testing.assert_allclose(land.aperture([1, 2]), [0.075, 0.0375])
    theta = np.array([0.0, -0.03, 0.03, 0.04, 2 * np.pi])
    np.testing.assert_array_equal(
        land.contains([[1], [2]], theta),
        [[True, True, True, False, True], [True, False, False, False, True]],
    )
    assert land.contains(1, 0.0375) and land.contains(1, -0.0375)
    rotated = ts.Land(section=weld, count=10, span=0.05, angle=3.0)
    assert rotated.area(cone) == pytest.approx(cone.area * 0.5 / (2 * np.pi))
    assert rotated.contains(1, 3)
    assert rotated.contains(1, 3 - 2 * np.pi / 10)
    assert not rotated.contains(1, 3.05)


def test_avoid_an_overlap_inside_an_arc_or_near_a_pole():
    dome = ts.Shell(surface=ts.Sphere(1.1), section=sheet)
    with pytest.raises(ValueError, match="pole"):
        land.area(dome)
    arc = ts.Shell(
        surface=ts.CircularArc(radius_start=0.15, radius=1, angle_start=-0.35, angle_end=0.35),
        section=sheet,
    )
    with pytest.raises(ValueError, match="overlap"):
        land.area(arc)


@pytest.mark.parametrize(
    "args",
    (
        {},
        dict(width=0.01, span=0.1),
        dict(count=True, width=0.1),
        dict(count=6, span=np.pi / 3),
        dict(width=0),
        dict(span=-1),
    ),
)
def test_invalid_land_declarations(args):
    with pytest.raises(ValueError):
        ts.Land(section=weld, **args)


def test_two_named_regions_and_sliced_area():
    p = ts.Pattern(width=0.1, count=4, angle=2 * np.pi)
    a = p.region("seam", weld, start=0.1, end=0.6)
    b = ts.Pattern(count=2, span=0.05, angle=0.3).region("doubler", weld)
    tube = ts.Shell(surface=ts.Cylinder(2, 4), section=sheet, elements=4, regions=(a, b))
    area = 4 * 0.1 * 2 + 2 * 0.05 * 2 * 4
    assert tube.mass == pytest.approx(2700 * 0.002 * (tube.area + area))
    asm = ts.Assembly({"tube": tube})
    sliced = asm.isolate("tube", elements=slice(1, 3)).parts["tube"]
    assert sliced.regions[0].start == 0
    assert sliced.regions[0].end == pytest.approx(0.7)
    assert sliced.regions[0].area(sliced) == pytest.approx(0.56)
    with pytest.raises(ValueError, match="overlap"):
        ts.Shell(surface=tube.surface, section=sheet, regions=(a, p.region("other", weld)))
    with pytest.raises(ValueError, match="Duplicate"):
        ts.Shell(surface=tube.surface, section=sheet, regions=(a, a))
    np.testing.assert_allclose(
        p.moments(2, (0, 1, 4)), [1, 0, 0, np.sinc(0.1 / np.pi), 0], atol=1e-13
    )


def test_offset_face_survives_an_axial_cut_with_a_partial_region():
    panel = ts.Shell(
        surface=ts.Cylinder(2.0, 4.0),
        section=sheet,
        elements=4,
        regions=(ts.Pattern(count=4, width=0.1).region("strip", weld, start=0.25, end=0.6),),
    )
    original = ts.Assembly({"wall": panel}, pressure_offset=-0.02)
    cut = original.isolate("wall", elements=slice(1, 3))
    assert cut.pressure_offset == -0.02
    assert cut.pressure_volume == pytest.approx(np.pi * 1.98**2 * 2.0)
    assert cut.parts["wall"].regions[0].end == pytest.approx(0.7)
