"""Check interpolation independently with large rigid motions on curved profiles."""

import numpy as np
import pytest

import tensyl as ts
from tensyl.geometry.meridian import Cubic

pytest.importorskip("numba")


def _rotation(x, r):
    # Rotate the reference position (x,r cos(theta),r sin(theta)) about
    # the last Cartesian axis. Resolve its change in the old moving frame.
    c, s = np.cos(0.73) - 1.0, np.sin(0.73)
    return np.array(
        [
            [c * x, -s * r, 0, 0, 0],
            [c * r / 2, s * x, 0, c * r / 2, 0],
            [0, 0, -s * x, 0, -c * r / 2],
        ]
    )


@pytest.mark.parametrize(
    "surface",
    [
        ts.Cylinder(1.0, 3.0),
        Cubic(((0, 1), (0.4, 0.9), (0.75, 0.92), (1, 1))),
        ts.ConicalFrustum(1.0, 2.0, 3.0),
        ts.ConicalFrustum(2.0, 1.0, 3.0),
        ts.Sphere(1.2),
        ts.SphericalCap(1.9, 0.78),
        ts.EllipsoidalHead(radius=1.8, depth=0.4, end="start"),
        ts.EllipsoidalHead(radius=1.6, depth=2.4, end="end", cut_radius=0.5),
        ts.CircularArc(radius_start=1.0, radius=3.0, angle_start=0.1, angle_end=-0.5),
        ts.CircularArc(radius_start=1.0, radius=2.0, angle_start=-0.4, angle_end=0.2),
    ],
)
@pytest.mark.parametrize("cluster", [None, "start", "both"])
def test_finite_rigid_rotation_has_zero_strain_after_interpolation(surface, cluster):
    from tensyl.shells.element.harmonics import basis, fields
    from tensyl.shells.element.kinematics import measures
    from tensyl.shells.element.mesh import discretize

    part = ts.Shell(
        surface=surface,
        wall=ts.Wall(ts.Sheet(0.01, ts.IsotropicMaterial(70000000000.0, 0.3))),
        elements=3,
        cluster=cluster,
    )
    m = discretize(ts.Assembly({"part": part}), 5)
    q = np.empty((len(m.nodes), 6, 5))
    for row, (x, r, tx, tr) in zip(q, m.nodes, strict=True):
        row[::2] = _rotation(x, r)
        # Translate the rotated shell by (0.8, 0.3, 0.2) in Cartesian
        # coordinates. The two transverse components use order one.
        row[0, 0] += 0.8
        row[2, 1:3] += [0.3, 0.2]
        row[4, 1:3] += [0.2, -0.3]
        v = _rotation(tx, tr)
        row[1] = tx * v[0] + tr * v[1]
        row[3] = -tr * v[0] + tx * v[1]
        row[5] = v[2]
    phi = basis((0, 1, 2), np.linspace(0, 2 * np.pi, 13))
    u = np.einsum("eqijk,ekw->eqijw", m.shape, q.reshape(-1, 5)[m.indices])
    field = fields(u[:, :, None], phi, np)
    eta, _ = measures(field, m.reference[:, :, None])
    # Second angular derivatives near a pole amplify arithmetic errors by 1/r².
    np.testing.assert_allclose(eta, 0.0, atol=2e-10)


def test_curved_shape_functions_recover_cubic_limit_and_exact_endpoint_data():
    from tensyl.shells.element.mesh import hermite_basis

    x = np.linspace(0, 1, 13)
    for new, old in zip(hermite_basis(x, 1e-10), hermite_basis(x, 0.0), strict=True):
        np.testing.assert_allclose(new, old, rtol=1e-13, atol=2e-14)
    values, derivatives, _ = hermite_basis(x, np.pi)
    np.testing.assert_array_equal(values[[0, -1]], np.eye(4)[::2])
    np.testing.assert_array_equal(derivatives[[0, -1]], np.eye(4)[1::2])
