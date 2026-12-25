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
