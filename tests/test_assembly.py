"""Geometry checks independent of a shell mesh or constitutive solver."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

SECTION = ts.prepare(ts.Skin(thickness=0.002, material=ts.IsotropicMaterial(70.0e9, 0.33, 2700)))


def shell(surface):
    return ts.Shell(surface=surface, section=SECTION)


def test_ellipsoid_joined_to_barrel():
    a, b, length = 1.5, 0.75, 4.0
    first = shell(ts.EllipsoidalHead(radius=a, depth=b, end="start"))
    last = shell(ts.EllipsoidalHead(radius=a, depth=b, end="end"))
    parts = {"aft": first, "barrel": shell(ts.Cylinder(a, length)), "forward": last}
    assembly = ts.Assembly(parts)
    parts.clear()
    assert assembly.closed and assembly.length == pytest.approx(2 * b + length)
    assert assembly.volume == pytest.approx(
        4 * np.pi * a**2 * b / 3 + np.pi * a * a * length, rel=1e-13
    )
    eccentricity = np.sqrt(1 - (b / a) ** 2)
    spheroid = 2 * np.pi * (a * a + b * b * np.arctanh(eccentricity) / eccentricity)
    assert assembly.area == pytest.approx(spheroid + 2 * np.pi * a * length, rel=1e-13)
    assert assembly.mass == pytest.approx(assembly.area * 5.4)
    np.testing.assert_allclose(
        assembly.at("barrel", u=[0.0, 0.5, 1.0]).x, [b, b + 2, b + 4], atol=1.0e-14
    )
    np.testing.assert_allclose(assembly.at("aft", u=0.0).curvature, [-b / a**2] * 2, atol=1.0e-14)
    np.testing.assert_allclose(
        assembly.at("forward", u=0.0).curvature, [-a / b**2, -1 / a], atol=1.0e-14
    )
    np.testing.assert_allclose(assembly.at("barrel", u=1.0).curvature, [0.0, -1 / a], atol=1.0e-14)
    assert assembly.at("forward", u=1.0).radius == 0.0
    np.testing.assert_allclose(assembly.at("forward", u=1.0).normal, [1.0, 0.0], atol=1.0e-14)
    with pytest.raises(KeyError, match="barrel"):
        assembly.at("tank", u=0.4)


def test_sphere_cap_and_frustum():
    sphere = shell(ts.Sphere(2.0))
    cap = shell(ts.SphericalCap(2.0, np.pi / 3))
    assert sphere.area == pytest.approx(16 * np.pi, rel=1.0e-13)
    assert sphere.volume == pytest.approx(32 * np.pi / 3, rel=1.0e-13)
    assert cap.area == pytest.approx(4 * np.pi, rel=1.0e-13)
    assert cap.volume == pytest.approx(5 * np.pi / 3, rel=1.0e-13)
    frustum = shell(ts.ConicalFrustum(3.0, 1.0, 4.0))
    assert frustum.volume == pytest.approx(np.pi * 4 * 13 / 3, rel=1.0e-13)
    assert frustum.area == pytest.approx(np.pi * 4 * np.hypot(4.0, 2.0), rel=1.0e-13)
    for u in (0.2, 0.6, 0.9):
        q = ts.meridian(frustum.surface, u)
        np.testing.assert_allclose(q.normal, np.array([1, 2]) / np.sqrt(5), atol=1.0e-14)
        np.testing.assert_allclose(
            sorted(q.curvature), [-2 / (np.sqrt(5) * (3 - 2 * u)), 0], atol=1.0e-14
        )


def test_truncated_head_and_tangent_arc():
    head = shell(ts.EllipsoidalHead(radius=2.0, depth=1.0, cut_radius=1.0, end="end"))
    assert head.length == pytest.approx(np.sqrt(0.75))
    assert ts.meridian(head.surface, 1).radius == 1.0
    arc = ts.CircularArc(radius_start=2.0, radius=5.0, angle_start=0.0, angle_end=-0.4)
    assembly = ts.Assembly({"body": shell(ts.Cylinder(2.0, 3.0)), "nose": shell(arc)})
    assert not assembly.closed
    assert assembly.parts["nose"].arc_length == pytest.approx(2.0)
    u = np.linspace(0.1, 0.9, 9)
    stations = assembly.at("nose", u=u)
    np.testing.assert_allclose(np.hypot(stations.x - 3, stations.radius + 3), 5.0, atol=1.0e-14)
    np.testing.assert_allclose(stations.curvature[:, 0], -0.2, atol=1.0e-14)


@pytest.mark.parametrize(
    "surface",
    [
        ts.EllipsoidalHead(radius=2.0, depth=0.7, end="start", cut_radius=0.2),
        ts.EllipsoidalHead(radius=2.0, depth=0.7, end="end"),
        ts.CircularArc(radius=10.0, radius_start=3.0, angle_start=-0.3, angle_end=0.2),
        ts.Sphere(1.0),
    ],
)
def test_parametric_derivatives(surface):
    u = np.linspace(0.1, 0.9, 9)
    eps = 1.0e-6
    left, center, right = [ts.meridian(surface, u + d) for d in (-eps, 0, eps)]
    for key in ("x", "radius", "x_u", "radius_u"):
        expected = (getattr(right, key) - getattr(left, key)) / (2 * eps)
        attr = key + ("u" if key.endswith("_u") else "_u")
        np.testing.assert_allclose(getattr(center, attr), expected, atol=1.0e-8, rtol=1.0e-8)


def test_open_cut_unknown_mass_and_bad_joints():
    barrel = shell(ts.Cylinder(2.0, 1.0))
    missing = ts.prepare(ts.Skin(thickness=0.01, material=ts.IsotropicMaterial(1.0, 0.3)))
    assert ts.Assembly({"b": replace(barrel, section=missing)}).mass is None
    with pytest.raises(ValueError, match="length"):
        shell(ts.Cylinder(2.0, 0))
    with pytest.raises(ValueError, match="unequal"):
        ts.Assembly({"a": barrel, "b": shell(ts.Cylinder(3.0, 2.0))})
    with pytest.raises(ValueError, match="corner"):
        ts.Assembly({"a": barrel, "b": shell(ts.ConicalFrustum(2.0, 1.0, 3.0))})
    with pytest.raises(ValueError, match="pole"):
        ts.Assembly({"a": shell(ts.Sphere(1.0)), "b": shell(ts.Sphere(1.0))})
    with pytest.raises(ValueError, match="axis"):
        ts.CircularArc(radius=10.0, radius_start=0.1, angle_start=-0.5, angle_end=0.5)
    with pytest.raises(ValueError, match="normalized"):
        ts.meridian(barrel.surface, 1.01)
