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
