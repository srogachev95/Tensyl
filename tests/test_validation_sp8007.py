"""Check all eleven barred constants in NASA SP-8007, section 4.1.2.6."""

import numpy as np
import pytest

import tensyl as ts


@pytest.mark.parametrize(
    ("pattern", "z"), [("orthogrid", 0.32), ("isogrid", 0.0), ("isogrid", 0.32)]
)
def test_barred_coefficients(pattern, z):
    # The paper varies eccentricity independently. Superpose two drawings
    # about one datum to include the artificial zero-eccentricity case.
    m = ts.IsotropicMaterial(10.6e6, 0.33)
    t, area, inertia = 0.08, 0.03, 0.0012
    h = np.sqrt(12 * inertia / area)
    ea, ei, gj = m.E * area, m.E * inertia, m.G * 0.00025
    q = m.E * t / (1 - m.nu**2)
    d = q * t**2 / 12
    base = np.array([q, q, m.nu * q, m.G * t, 0.0, 0.0, 0.0, 0.0, d, d, 2 * d])
    if pattern == "orthogrid":
        # Equations 82–91, axial pitch b and hoop pitch r.
        b, r = 6.0, 8.0
        pairs = [(0.0, b), (np.pi / 2, r)]
        bend = ei + ea * z * z
        extra = [
            ea / b,
            ea / r,
            0,
            0,
            z * ea / b,
            z * ea / r,
            0,
            0,
            bend / b,
            bend / r,
            gj / b + gj / r,
        ]
    else:
        side = 6.0
        pairs = [(a, side * np.sqrt(3) / 2) for a in (0.0, np.pi / 3, -np.pi / 3)]
        e, f, g = np.sqrt(3) / (4 * side) * np.array([ea, ei, gj])
        extra = [
            3 * e,
            3 * e,
            e,
            e,
            3 * e * z,
            3 * e * z,
            e * z,
            e * z,
            3 * f + g,
            3 * f + g,
            6 * f + 2 * g,
        ]
    ribs = [ts.Rib(area / h, p, angle=a, GJ=gj) for a, p in pairs]
    grid = ts.Wall(ts.Grid(h, m, *ribs), datum="middle", offset=z)
    panel = ts.Section(ts.Wall(ts.Sheet(t, m)).abd + grid.abd)
    A, B, D = panel.A, panel.B, panel.D
    actual = np.array(
        [
            A[0, 0],
            A[1, 1],
            A[0, 1],
            A[2, 2],
            B[0, 0],
            B[1, 1],
            B[0, 1],
            B[2, 2],
            D[0, 0],
            D[1, 1],
            2 * D[0, 1] + 4 * D[2, 2],
        ]
    )
    expected = base + extra
    if pattern == "isogrid" and z:
        # Printed equations 97–98 omit the parallel-axis terms.
        assert np.all(actual[-3:] > 2 * expected[-3:])
        expected[-3:] += np.array([3, 3, 6]) * np.sqrt(3) * ea * z * z / (4 * side)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-9)
