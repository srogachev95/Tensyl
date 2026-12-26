"""Nemeth, NASA/TP-2011-216882, equations 30–39 with straight axial members."""

import numpy as np
import pytest

import tensyl as ts


@pytest.mark.parametrize("inward", [False, True])
@pytest.mark.parametrize(
    ("angles", "pitches"),
    [
        ([0.43], [4.0]),
        ([0.0, np.pi / 2], [3.0, 4.0]),
        ([0.0, np.pi / 3, -np.pi / 3], [3 * np.sqrt(3)] * 3),
        ([0.0, 0.67, -0.67], [2.0, 4.0, 4.0]),
        ([0.0, np.pi / 2, 0.67, -0.67], [3.0, 4.0, 2.4, 2.4]),
        ([0.0, np.pi / 2, 0.67, -0.67], [3.0, 4.0, 4.8, 4.8]),
    ],
)
def test_straight_members(angles, pitches, inward):
    m = ts.IsotropicMaterial(10.6e6, 0.33)
    t, h, w = 0.08, 0.62, 0.04
    skin = ts.Sheet(t, m)
    grid = ts.Grid(h, m, *(ts.Rib(w, p, angle=a) for p, a in zip(pitches, angles, strict=True)))
    wall = ts.Wall(grid, skin) if inward else ts.Wall(skin, grid)
    z = (-1 if inward else 1) * (h + t) / 2
    # A unit strip normal to the family contains 1/p ribs per unit width.
    ea, ei, gj = m.E * h * w, m.E * w * h**3 / 12, m.G * h * w**3 / 3
    reference = ts.Wall(skin).abd.copy()
    for a, p in zip(angles, pitches, strict=True):
        c, s = np.cos(a), np.sin(a)
        along = np.array([c * c, s * s, c * s])
        twist = np.array([-s * c, s * c, (c * c - s * s) / 2])
        extension = np.r_[along, z * along]
        reference += ea / p * np.outer(extension, extension)
        reference[3:, 3:] += (ei * np.outer(along, along) + gj * np.outer(twist, twist)) / p
    np.testing.assert_allclose(wall.abd, reference, rtol=1.0e-12, atol=1.0e-10)
