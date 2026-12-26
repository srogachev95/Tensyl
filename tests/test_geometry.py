"""One bounded meridian chart, including both poles."""

import numpy as np
import pytest

import tensyl as ts


@pytest.mark.parametrize("surface", [ts.Cylinder(2, 10), ts.ConicalFrustum(2, 2, 10)])
def test_station_is_a_fraction(surface):
    assert not hasattr(surface, "point_at")
    p = ts.meridian(surface, 0.5)
    assert p.x == 5
    np.testing.assert_allclose(p.curvature, [0, -0.5])


@pytest.mark.parametrize("surface", [ts.SphericalCap(2), ts.Sphere(2)])
def test_curvature_is_regular_at_poles(surface):
    p = ts.meridian(surface, [0.0, 0.5, 1.0])
    np.testing.assert_allclose(p.radius, [0, 2, 0], atol=1e-14)
    np.testing.assert_allclose(p.curvature, -0.5)


def test_cubic_extrema_inside_a_land_and_sliced_parameter():
    from tensyl.geometry.meridian import Cubic, ProfileSlice
    from tensyl.shells.drawing.lands import min_radius

    # The radius is 1 - 2.4u(1-u), with a minimum of 0.4 at 1/2.
    curve = Cubic(((0, 1), (0.25, 0.2), (0.75, 0.2), (1, 1)))
    wall = ts.Wall(ts.Sheet(0.01, ts.IsotropicMaterial(70e9, 0.3)))
    shell = ts.Shell(surface=curve, wall=wall, elements=3)
    assert min_radius(shell, 0, 1) == pytest.approx(0.4)
    assert min_radius(shell, 0, 0.25) == pytest.approx(0.55)
    assert ts.meridian(curve, 0.5).curvature[0] > 0
    arc = ProfileSlice(curve, 0, 0.75)
    piece = ts.Shell(surface=arc, wall=wall)
    assert min_radius(piece, 0.5, 1) == pytest.approx(0.4)
    assert min_radius(piece, 0, 1 / 3) == pytest.approx(0.55)
    strip = ts.Land(wall=wall, count=6, width=0.45)
    with pytest.raises(ValueError, match="overlap"):
        ts.Shell(surface=curve, wall=wall, regions=(strip,))
    with pytest.raises(ValueError, match="offset pressure"):
        ts.Assembly({"wall": piece}, pressure_offset=0.1)


def test_cubic_rejects_sharp_apex_nonregular_points_and_corner():
    from tensyl.geometry.meridian import Cubic

    with pytest.raises(ValueError, match="radial tangent"):
        Cubic(((0, 0), (1, 1), (2, 1), (3, 1)))
    with pytest.raises(ValueError, match="zero speed"):
        Cubic(((0, 1), (0, 1), (2, 1), (3, 1)))
    with pytest.raises(ValueError, match="tangent vectors"):
        Cubic(((0, 1), (1, 1), (2, 1), (3, 1), (4, 2), (5, 2), (6, 2)))
