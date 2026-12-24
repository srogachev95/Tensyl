"""Angular integration, force pickup and consistency with the wider Fourier operator."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
METAL = ts.IsotropicMaterial(70e9, 0.3, density=2700, alpha=23e-6)
PANEL = ts.prepare(ts.Skin(thickness=0.002, material=METAL))
WELD = ts.prepare(ts.Skin(thickness=0.004, material=METAL, offset=-0.001))
BANDS = ts.Land(count=10, section=WELD, width=0.075)
FILL = ts.Case(name="fill", pressure=50000, caps=True)


CYLINDER = ts.Cylinder(1.5, 4)


def tube(*, section=PANEL, surface=CYLINDER, n=16):
    shell = ts.Shell(surface=surface, section=section, elements=n)
    return ts.Assembly({"wall": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())


def test_two_thicknesses_under_equal_strain():
    metal = ts.IsotropicMaterial(70e9, 0, density=2700, alpha=23e-6)
    sheet = ts.prepare(ts.Skin(thickness=0.002, material=metal))
    weld = ts.prepare(ts.Skin(thickness=0.004, material=metal))
    base = tube(section=sheet)
    model = base.fourier(orders=[0, 10, 20], lands={"wall": replace(BANDS, section=weld)})
    eps = 0.002
    temp = 18.0
    solution = model.solve(ts.Case(name="pull", extension=eps * 4))
    a = solution.at("wall", u=0.5, theta=0)
    b = solution.at("wall", u=0.5, theta=0.31)
    strain = eps + eps**2 / 2
    assert a.strain[0] == pytest.approx(strain, rel=1e-12)
    assert b.strain[0] == pytest.approx(strain, rel=1e-12)
    assert a.membrane_force[0] / b.membrane_force[0] == pytest.approx(2)
    # First Piola end force from differentiated Green strain and integrated gauge.
    area = 0.002 * (2 * np.pi * 1.5 + 10 * 0.075)
    expected = area * metal.E * strain * (1 + eps)
    assert solution.reactions[1, 0, 0] == pytest.approx(expected, rel=2e-13)
    assert model.mass == pytest.approx(area * 4 * 2700)
    # Uniform temperature and a common coefficient of expansion must be
    # stress free under compatible unconstrained expansion. On the clamped
    # cuts use the exact axial reaction for nu=0 and linear kinematics.
    heat = model.solve(ts.Case(name="heat", delta_temperature=temp), geometry="linear")
    assert heat.reactions[1, 0, 0] == pytest.approx(-area * metal.E * 23e-6 * temp, rel=1e-12)


def test_clocking_edge_limits_and_uniform_section_limit():
    base = tube()

    def prep(land):
        return base.fourier(orders=range(0, 41, 10), lands={"wall": land})

    a = prep(BANDS).solve(FILL)
    rotated = prep(replace(BANDS, angle=0.125, quadrature=23)).solve(FILL)
    assert a.residual < 1e-8
    # Angular covariance tests both quadrature and sine-phase signs.
    for n in (0, 10, 20, 30, 40):
        np.testing.assert_allclose(
            rotated.amplitude(n) * np.exp(1j * n * 0.125), a.amplitude(n), rtol=1e-9, atol=1e-13
        )
    assert np.max(abs(a.amplitude(10))) > 1e-5
    same = prep(replace(BANDS, section=PANEL)).solve(FILL)
    np.testing.assert_allclose(same.amplitude(0), base.solve(FILL).displacements, atol=1e-12)
    np.testing.assert_allclose(same.amplitude(10), 0, atol=1e-13)
    seam = a.at("wall", u=0.5, theta=0.025)
    other = a.at("wall", u=0.5, theta=0.025, region="acreage")
    assert seam.section is WELD and other.section is PANEL
    np.testing.assert_array_equal(seam.strain, other.strain)
    assert abs(seam.membrane_force[0] - other.membrane_force[0]) > 100
    with pytest.raises(ValueError, match="outside"):
        a.at("wall", u=0.5, theta=0, region="acreage")
    with pytest.raises(ValueError, match="crosses"):
        a.at("wall", u=0.5, theta=[0, 0.2])
    with pytest.raises(ValueError, match="sector"):
        base.fourier(orders=[0, 3], lands={"wall": BANDS})


@pytest.mark.parametrize("surface", [ts.Cylinder(1.5, 4), ts.ConicalFrustum(1.0, 1.5, 4)])
def test_analytic_band_moments_and_directional_derivative(surface):
    base = tube(surface=surface, n=8)
    model = base.fourier(orders=[0, 2, 8, 10, 20], lands={"wall": BANDS})
    proj = model._projection
    strip = proj.strips[0]
    radius = strip.reference[..., 0]
    angle = 0.075 / radius
    # Each sector has five lands. Order eight cancels and order ten
    # integrates analytically across the physical arc at each radius.
    phi = strip.phi
    weights = strip.weights / base._mesh.weights[..., None]
    for n, k in [(0, 0), (8, 3), (10, 5), (20, 7)]:
        exact = angle / BANDS.period * np.sinc(n * angle / (2 * np.pi)) if n % 10 == 0 else 0.0
        np.testing.assert_allclose(np.sum(weights * phi[..., 0, k], axis=-1), exact, atol=2e-15)
    rng = np.random.default_rng(322)
    q = rng.normal(size=(8, 12 * model.width)) * 1e-5
    v = rng.normal(size=q.shape)
    args = base._args(FILL, 1.0)
    f, k = proj.derivatives(q, args, 0.0)
    np.testing.assert_allclose(f, proj.residual(q, args, 0.0), rtol=1e-11, atol=1e-6)
    dv = proj.product(q, v, args, 0.0)
    np.testing.assert_allclose(np.einsum("eij,ej->ei", k, v), dv, rtol=1e-9, atol=1e-5)
    h = 1e-8
    diff = (proj.residual(q + h * v, args, 0.0) - proj.residual(q - h * v, args, 0.0)) / (2 * h)
    assert np.linalg.norm(diff - dv) < 1.0e-8 * np.linalg.norm(dv)


def test_full_sector_preserves_symmetry_breaking_work_and_imbalance():
    from tensyl.shells._band import multiply
    from tensyl.shells._matrix_free import CoupledTangent

    base = tube(n=8)
    land = replace(BANDS, count=3, width=0.19, angle=0.4)
    sector = base.fourier(orders=[0, 3, 6], lands={"wall": land})
    full = base.fourier(orders=range(7), lands={"wall": land}, angles=27)
    a = sector.solve(FILL)
    b = full.solve(FILL)
    assert a.model.base is b.model.base
    for n in (0, 3, 6):
        np.testing.assert_allclose(a.amplitude(n), b.amplitude(n), atol=1e-12)
    for n in (1, 2, 4, 5):
        np.testing.assert_allclose(b.amplitude(n), 0, atol=1e-13)
    op = CoupledTangent(a, range(7), angles=27)
    assert op.equilibrium_residual < 1e-8
    # Trigger all harmonics including those excluded by the smaller
    # equilibrium sector. Compare with a full direct Hessian on that space.
    rng = np.random.default_rng(594)
    v = rng.normal(size=op.shape[0])
    w = rng.normal(size=op.shape[0])
    reference = op.metric.expand(v).ravel() @ multiply(b._tangent, op.metric.expand(w).ravel())
    assert v @ (op @ w) == pytest.approx(reference, rel=1e-9)
    assert w @ (op @ v) == pytest.approx(reference, rel=1e-9)
    wide = CoupledTangent(a, range(10))
    assert wide.equilibrium_residual > 1e-4
