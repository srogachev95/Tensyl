"""Objectivity, constant-strain patches and consistent pressure work."""

import numpy as np
import pytest

import tensyl as ts
from tensyl.shells.element.kinematics import measures


def test_rigid_rotation_and_translation_of_a_curved_patch():
    # Build exact derivatives of a rigid motion in Cartesian components.
    # Convert them to derivatives in the moving cylindrical basis at theta=0.
    radius = 2.0
    spin = np.array([[0.0, 0, 0], [0, 0, -1], [0, 1, 0]])
    angle = 1.37
    c, s = np.cos(angle), np.sin(angle)
    change = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]) - np.eye(3)
    x = np.array([0.4, radius, 0])
    t = np.array([0.6, 0.8, 0])
    n = np.array([-0.8, 0.6, 0])
    u = change @ x + [0.32, -0.17, 1.2]
    us = change @ t
    ut = change @ spin @ x - spin @ u
    field = np.stack(
        [
            u,
            us,
            change @ (-0.1 * n),
            ut,
            change @ spin @ t - spin @ us,
            change @ spin @ spin @ x - 2 * spin @ ut - spin @ spin @ u,
        ]
    )
    strain, _ = measures(field, np.array([radius, 0.6, 0.8, -0.1]))
    np.testing.assert_allclose(strain, 0.0, atol=2.0e-15)


def test_cylinder_metric_and_volume_increment():
    radius, du, dv = 3.0, -0.07, 0.12
    field = np.zeros((6, 3))
    field[0, 1] = dv
    field[1, 0] = du
    strain, volume = measures(field, np.array([radius, 1.0, 0.0, 0.0]))
    np.testing.assert_allclose(
        strain,
        [du + 0.5 * du**2, dv / radius + 0.5 * (dv / radius) ** 2, 0.0, 0.0, dv / radius**2, 0.0],
        atol=1.0e-15,
    )
    # Work per unit initial surface area. End caps remain planar.
    assert volume == pytest.approx(
        ((radius + dv) ** 2 * (1 + du) - radius**2) / (2 * radius), rel=1.0e-13
    )


def test_axisymmetric_tangent_including_pressure_and_thermal_load():
    jax = pytest.importorskip("jax")
    from tensyl.shells.element._kernel import derivatives, residual
    from tensyl.shells.element._mesh import discretize

    before = jax.config.x64_enabled
    wall = ts.Orthogrid(
        skin_thickness=0.02,
        total_height=0.08,
        rings=ts.Ribs(width=0.005, pitch=0.15),
        stringers=ts.Ribs(width=0.007, pitch=0.12),
        material=ts.IsotropicMaterial(70e9, 0.33, alpha=23e-6),
        side="inward",
    )
    shell = ts.Shell(
        surface=ts.EllipsoidalHead(radius=1.0, depth=0.5, end="end", cut_radius=0.15),
        section=ts.prepare(wall),
        elements=6,
    )
    mesh = discretize(ts.Assembly({"head": shell}), 5)
    rng = np.random.default_rng(231)
    q = rng.normal(size=(6, 12)) * 1.0e-3
    direction = rng.normal(size=q.shape)
    args = (
        mesh.shape,
        mesh.reference,
        mesh.weights,
        mesh.abd,
        12.0 * mesh.thermal,
        np.full(6, 2.0e6),
    )
    r, k = derivatives(q, *args)
    assert r.dtype == k.dtype == np.dtype(np.float64)
    assert jax.config.x64_enabled == before
    assert np.linalg.norm(k - k.swapaxes(1, 2)) / np.linalg.norm(k) < 1.0e-13
    h = 1.0e-7
    diff = (residual(q + h * direction, *args) - residual(q - h * direction, *args)) / (2 * h)
    exact = np.einsum("eij,ej->ei", k, direction)
    assert np.linalg.norm(diff - exact) / np.linalg.norm(exact) < 1.0e-8


def test_hermite_patch_tracks_distance_with_unequal_element_lengths():
    pytest.importorskip("scipy")
    from tensyl.shells.element._mesh import discretize

    s = ts.prepare(ts.Skin(thickness=0.002, material=ts.IsotropicMaterial(1.0e9, 0.2)))
    model = ts.Assembly(
        {
            "a": ts.Shell(surface=ts.Cylinder(2.0, 0.5), section=s, elements=3),
            "b": ts.Shell(surface=ts.Cylinder(2.0, 4.0), section=s, elements=5),
        }
    )
    mesh = discretize(model, 5)
    q = np.zeros(mesh.size)
    q[mesh.translations[:, 0]] = 0.02 * mesh.nodes[:, 0] + 0.75
    q[mesh.indices[:, [1, 7]]] = 0.02
    value = np.einsum("eqijk,ek->eqij", mesh.shape, q[mesh.indices])
    np.testing.assert_allclose(value[:, :, 1, 0], 0.02, atol=2.0e-14)
    np.testing.assert_allclose(value[:, :, 2], 0.0, atol=1.0e-13)
    assert mesh.weights.sum() * 2 * np.pi == pytest.approx(model.area, rel=1.0e-13)
