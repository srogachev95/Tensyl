"""End-resultant work, invariance, convergence and angle projection of the full tangent."""

import runpy
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
R = 2.0
L = 16.0
T = 0.01
E = 70e9
METAL = ts.IsotropicMaterial(E, 0.33, density=2700, alpha=23e-6)
SECTION = ts.prepare(ts.Skin(thickness=T, material=METAL))
UNPRESSURIZED = ts.Case(name="dry")


def beam(elements=40):
    part = ts.Shell(surface=ts.Cylinder(R, L), section=SECTION, elements=elements)
    return ts.Assembly({"wall": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge())


@pytest.fixture(scope="module")
def coupled():
    return beam().fourier(orders=range(4))


def test_resultants_and_thin_tube_limits(coupled):
    moment = 1e6
    force = 1e5
    torque = 1e6

    def solve(load):
        return coupled.solve(UNPRESSURIZED, loads=[load], geometry="linear")

    r = solve(ts.BendingMoment(moment=moment))
    s = r.at("wall", u=0.5, theta=[0.0, np.pi / 2, np.pi])
    # Saint-Venant axial field away from the end boundary layers.
    np.testing.assert_allclose(
        s.membrane_force[:, 0],
        moment / (np.pi * R**2) * np.array([1.0, 0.0, -1.0]),
        rtol=5.0e-6,
        atol=1e-6,
    )
    # Compare the first-order deflection to a tube in pure bending.
    # Edge effects remain in the shell. I=pi R^3 t.
    assert r.amplitude(1)[-1, 1].real == pytest.approx(
        -moment * L**2 / (2 * E * np.pi * R**3 * T), rel=0.01
    )
    np.testing.assert_allclose(r.amplitude(2), 0.0, atol=1e-11)
    np.testing.assert_allclose(r.amplitude(0), 0.0, atol=1e-11)
    # The support's generalized moment includes the normal slope work.
    q = r.reactions[0]
    assert R * q[0, 1] - q[3, 1] == pytest.approx(-moment, rel=2e-9)
    r = solve(ts.LateralForce(force=force))
    q = r.reactions[0]
    assert q[2, 1] - q[4, 2] == pytest.approx(-force, rel=2e-9)
    assert R * q[0, 1] - q[3, 1] == pytest.approx(force * L, rel=2e-9)
    r = solve(ts.Torque(torque=torque))
    # Axis 2 on the shell is negative theta. The membrane limit omits
    # the smaller torsional curvature contribution of order (t/R)^2.
    state = r.at("wall", u=0.5, theta=0.0)
    assert state.membrane_force[2] == pytest.approx(-torque / (2 * np.pi * R**2), rel=2.0e-5)
    assert R * r.reactions[0, 4, 0] == pytest.approx(-torque, rel=2e-9)
    assert r.amplitude(0)[-1, 2] == pytest.approx(
        torque * L / (METAL.G * 2 * np.pi * R**2 * T), rel=2.0e-5
    )


def test_nonlinear_ovalization_rotation_and_order_refinement(coupled):
    def bent(model, load, angle=0.0):
        return model.solve(UNPRESSURIZED, loads=[ts.BendingMoment(moment=load, angle=angle)])

    small = bent(coupled, 1e5)
    twice = bent(coupled, 2e5)
    ratio = twice.amplitude(2)[-1, 1] / small.amplitude(2)[-1, 1]
    assert ratio.real == pytest.approx(4.0, rel=3e-4)
    angle = 0.537
    r = bent(coupled, 3.0e6)
    rotated = bent(coupled, 3.0e6, angle)
    for n in coupled.orders:
        np.testing.assert_allclose(
            rotated.amplitude(n),
            r.amplitude(n) * np.exp(-1j * n * angle),
            rtol=1.0e-6,
            atol=1.0e-10,
        )
    grid = np.linspace(0.05, 1.0, 11)[:, None]
    theta = np.linspace(0.0, 2 * np.pi, 17)
    original = r.at("wall", u=grid, theta=theta)
    moved = rotated.at("wall", u=grid, theta=theta + angle)
    assert moved.shape == (11, 17) and moved[1, 3].theta == theta[3] + angle
    np.testing.assert_allclose(moved.strain, original.strain, rtol=1.0e-6, atol=1.0e-12)
    np.testing.assert_allclose(
        moved.skin_stress(face="inward"),
        original.skin_stress(face="inward"),
        rtol=1.0e-6,
        atol=0.05,
    )
    fine = bent(beam(80).fourier(orders=range(5), angles=25), 3.0e6)
    # The ovalization amplitude converges more slowly than midspan N11.
    assert r.amplitude(2)[-1, 1].real == pytest.approx(fine.amplitude(2)[-1, 1].real, rel=0.005)
    for state in (r, fine):
        assert state.residual < 1e-8 and state.positive_definite
        assert state.at("wall", u=0.5, theta=np.pi).membrane_force[0] == pytest.approx(
            -244980, rel=0.0003
        )


def test_angular_projection_matches_residual_derivative(coupled):
    from tensyl.shells import _harmonics

    rng = np.random.default_rng(123)
    args = coupled.base._args(
        ts.Case(name="hot", pressure=1.0e5, caps=True, delta_temperature=37.0), 1.0
    )
    u = rng.normal(scale=0.001, size=(40, 12 * coupled.width))
    v = rng.normal(size=u.shape)
    phi = coupled._phi
    _, H = _harmonics.derivatives(u, *args, phi=phi)
    np.testing.assert_allclose(H, H.swapaxes(-1, -2), atol=1.0e-5, rtol=1.0e-10)
    exact = H @ v[..., None]
    h = 1.0e-6
    diff = (
        _harmonics.residual(u + h * v, *args, phi=phi)
        - _harmonics.residual(u - h * v, *args, phi=phi)
    ) / (2 * h)
    assert np.linalg.norm(diff - exact[..., 0]) / np.linalg.norm(diff) < 1.0e-8


def test_closed_meridian_and_pressure_preload(coupled):
    pressure = ts.Case(name="pressurized", pressure=1e5, caps=True)
    head = ts.Assembly(
        {
            "cap": ts.Shell(
                surface=ts.EllipsoidalHead(radius=2.0, depth=1.0, end="end"),
                section=SECTION,
                elements=40,
            )
        }
    ).prepare(start=ts.Edge.clamped())
    expected = head.solve(pressure)
    cap = head.fourier(orders=range(4)).solve(pressure)
    np.testing.assert_allclose(cap.amplitude(0), expected.displacements, atol=1.0e-11)
    np.testing.assert_allclose(cap.amplitude(1), 0.0, atol=1.0e-11)
    with pytest.raises(ValueError, match="pole"):
        cap.at("cap", u=1.0, theta=0.0)
    preload = coupled.base.solve(pressure)
    loads = [ts.LateralForce(force=1e5)]
    final = coupled.solve(pressure, initial=preload, loads=loads)
    again = coupled.solve(pressure, loads=loads, initial=final)
    assert again.iterations == 1
    assert abs(final.amplitude(1)[-1, 0]) < 1.0e-14
    np.testing.assert_allclose(
        final.at("wall", u=0.4, theta=[0.0, np.pi]).membrane_force[:, 1], 2.0e5, rtol=1.0e-4
    )
    np.testing.assert_allclose(
        final.amplitude(1), coupled.solve(pressure, loads=loads, steps=3).amplitude(1), atol=1.0e-10
    )


def test_repeated_sector_matches_full_period():
    base = beam(12)
    sector = base.fourier(orders=[0, 2, 4])
    assert sector.repeats == 2 and sector.angles == 9
    full = base.fourier(orders=range(5))
    loads = [ts.RingLoad(order=2, sine=(0.0, 100.0, 0.0))]
    a = sector.solve(UNPRESSURIZED, loads=loads)
    b = full.solve(UNPRESSURIZED, loads=loads)
    for n in sector.orders:
        np.testing.assert_allclose(a.amplitude(n), b.amplitude(n), atol=1.0e-10, rtol=1.0e-6)
    np.testing.assert_allclose(b.amplitude(1), 0.0, atol=1.0e-11)


def test_invalid_support_or_angular_coverage(coupled):
    for orders in ((1, 2), (0,)):
        with pytest.raises(ValueError, match="zero"):
            coupled.base.fourier(orders=orders)
    with pytest.raises(ValueError, match="angles"):
        coupled.base.fourier(orders=[0, 2, 3], angles=6)
    with pytest.raises(ValueError, match="cap"):
        coupled.solve(
            ts.Case(name="p", pressure=10.0, caps=True), loads=[ts.BendingMoment(moment=1.0e4)]
        )
    with pytest.raises(ValueError, match="order 4"):
        coupled.solve(UNPRESSURIZED, loads=[ts.RingLoad(order=4, cosine=(0, 1, 0))])
    with pytest.raises(ValueError, match="restrained"):
        coupled.solve(UNPRESSURIZED, loads=[ts.Torque(at="start", torque=1.0)])
    free = coupled.base.assembly.prepare(start=ts.Edge(), end=ts.Edge()).fourier(orders=[0, 1])
    with pytest.raises(ValueError, match="lateral"):
        free.solve(UNPRESSURIZED, loads=[ts.LateralForce(force=1.0)])


def test_example():
    out = runpy.run_path(
        str(Path(__file__).resolve().parents[1] / "docs/examples/scripts/bending.py")
    )
    assert out["state"].shape == (41, 72)
