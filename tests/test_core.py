"""Check transverse shear against a direct through-thickness solution of one long wave.

Unknowns are u(z) cos kx, v(z) cos kx and one deflection W sin kx, so shear stress is found, not
assumed. As the wave gets longer, W must approach 1/(D k^4) + 1/(S k^2). Ribs have no twist here.
"""

import numpy as np
import pytest

import tensyl as ts
from tensyl.wall import Core, Grid, Rib, Section, Sheet, Wall, sandwich


def direct(wall, k, axis, n=24):
    i, pick = (0, [0, 1]) if axis == 0 else (1, [1, 0])
    size = 2 * n * len(wall.layers) + 1
    K = np.zeros((2 * size + 1, 2 * size + 1))
    points, weights = np.polynomial.legendre.leggauss(3)
    base = 0
    for j, (a, b) in enumerate(zip(wall.faces[:-1], wall.faces[1:], strict=True)):
        group = [v for v in wall.strips if v.layer == j]
        law = sum(s.share * s.law for s in group)[np.ix_([i, 2], [i, 2])]
        shear = sum(s.share * s.transverse for s in group)[np.ix_(pick, pick)] + 1e-2 * np.eye(2)
        h = (b - a) / n
        for e in range(n):
            nodes = base + 2 * e + np.arange(3)
            for s, w in zip(points, weights, strict=True):
                N = np.array([s * (s - 1) / 2, 1 - s * s, s * (s + 1) / 2])
                dN = np.array([s - 0.5, -2 * s, s + 0.5]) * 2 / h
                E, F = np.zeros((2, 2 * size + 1)), np.zeros((2, 2 * size + 1))
                for c in (0, 1):
                    E[c, 2 * nodes + c], F[c, 2 * nodes + c] = k * N, dN
                F[0, -1] = k
                K += w * h / 2 * (E.T @ law @ E + F.T @ shear @ F)
        base += 2 * n
    load = np.zeros(2 * size + 1)
    load[-1] = 1
    W = np.linalg.solve(K, load)[-1]
    return 1 / ((W - 1 / (wall.wave_bending[axis] * k**4)) * k * k)


def rib(angle, width=0.08, pitch=4.0):
    return Rib(width, pitch, angle=np.deg2rad(angle), GJ=0)


al = ts.IsotropicMaterial(E=10e6, nu=0.33, density=0.1)
ply = ts.OrthotropicPlyMaterial(E1=20e6, E2=1.4e6, G12=0.8e6, G13=0.8e6, G23=0.5e6, nu12=0.3)
skin = Sheet(0.1, al)
cases = {
    "solid sheet": Wall(skin),
    "sandwich": Wall(
        Sheet(0.03, al), Core(0.5, G13=45e3, G23=22e3), Sheet(0.05, al), datum="middle"
    ),
    "0/90 grid": Wall(skin, Grid(0.5, al, rib(0), rib(90, 0.12, 6.0))),
    "+-45 grid": Wall(skin, Grid(0.5, al, rib(45), rib(-45))),
    "isogrid": Wall(skin, Grid(0.5, al, rib(0), rib(60), rib(-60))),
    "one rib at 30": Wall(skin, Grid(0.5, al, rib(30))),
    "0/45/-45/90": Wall(*(Sheet(0.01, ply, angle=np.deg2rad(a)) for a in (0, 45, -45, 90))),
    "30/-30": Wall(*(Sheet(0.02, ply, angle=np.deg2rad(a)) for a in (30, -30))),
}


@pytest.mark.parametrize("name", cases)
def test_shear_matches_a_direct_wave_solution(name):
    wall = cases[name]
    k = 0.03 / (wall.faces[-1] - wall.faces[0])
    np.testing.assert_allclose(wall.shear, [direct(wall, k, i) for i in (0, 1)], rtol=5e-4)


def test_solid_sheet_shear_is_five_sixths():
    wall = Wall(skin)
    np.testing.assert_allclose(wall.shear, 5 / 6 * al.G * 0.1, rtol=1e-12)
    np.testing.assert_allclose(Section(wall.abd).wave_bending, wall.wave_bending)
    assert Wall(Grid(0.5, al, rib(0)), datum="inner").shear is None


def test_thin_faces_give_G_d2_over_c():
    core = Core(0.5, G13=45e3, G23=22e3)
    face = Sheet(0.0002, al)
    wall = sandwich(face, core, face)
    np.testing.assert_allclose(wall.shear, np.array([45e3, 22e3]) * 0.5002**2 / 0.5, rtol=1e-5)
    assert wall.areal_mass is None


def test_core_adds_no_in_plane_stiffness():
    core = Core(0.5, G13=45e3, G23=22e3)
    wall = sandwich(skin, core, skin)
    np.testing.assert_allclose(
        wall.abd, Wall(skin, offset=0.3).abd + Wall(skin, offset=-0.3).abd, atol=1e-9
    )


def test_blade_shear_matches_VQ_over_Ib():
    metal = ts.IsotropicMaterial(1e7, 0.0)
    wall = Wall(Sheet(0.1, metal), Grid(0.5, metal, rib(0)))
    # Per unit width, measured from the bottom. Q integrates the first
    # moment from the nearest free edge to the cut.
    z = (0.1 * 0.05 + 0.01 * 0.35) / 0.11
    inertia = 0.1**3 / 12 + 0.1 * (0.05 - z) ** 2 + 0.02 * 0.5**3 / 12 + 0.01 * (0.35 - z) ** 2

    def integral(depth, edge, width):
        return width * (edge**2 * depth**3 / 3 - edge * depth**4 / 4 + depth**5 / 20)

    q2 = integral(0.1, z, 1) + integral(0.5, 0.6 - z, 0.02)
    assert wall.shear[0] == pytest.approx(metal.G * inertia**2 / q2, rel=1e-12)


def test_honeycomb_shear_lies_between_its_bounds():
    r = 0.01198
    core = Core.honeycomb(0.5, al, foil=r, cell=np.sqrt(3))
    assert np.sqrt(3) / 2 - 1e-14 <= core.G13 / (al.G * r) <= 2.5 / 2.598
    assert pytest.approx(r * al.G / np.sqrt(3)) == core.G23
    other = Core.honeycomb(0.5, al, foil=r, cell=np.sqrt(3), ribbon=2)
    assert (other.G13, other.G23) == (core.G23, core.G13)


def test_honeycomb_is_near_the_supplier_value():
    metal = ts.IsotropicMaterial(E=10e6, nu=0.33, density=0.0972)
    r = 3.1 / 1728 / 0.0972 * 3 * np.sqrt(3) / 8
    core = Core.honeycomb(0.5, metal, foil=r * 0.125 / np.sqrt(3), cell=0.125)
    assert core.density is not None and core.density * 1728 == pytest.approx(3.1)
    np.testing.assert_allclose([core.G13, core.G23], [45e3, 22e3], rtol=0.2)
