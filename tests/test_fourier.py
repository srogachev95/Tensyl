"""Fourier energy, pole conditions and elastic stability under controlled pressure."""

import numpy as np
import pytest

import tensyl as ts
from tensyl.shells.element.kinematics import measures

pytest.importorskip("numba")


def sphere(n=48):
    metal = ts.IsotropicMaterial(10.6e6, 0.33)
    s = ts.prepare(ts.Skin(thickness=0.2, material=metal))
    return ts.Assembly({"s": ts.Shell(surface=ts.Sphere(165.0), section=s, elements=n)}).prepare()


def test_modal_polynomial_matches_physical_angular_quadrature():
    from tensyl.shells.system.band import multiply
    from tensyl.shells.system.fourier import FourierTangent

    ply = ts.OrthotropicPlyMaterial(130.0e9, 9.0e9, 4.0e9, 0.25, 5.0e9, 4.0e9)
    law = ts.laminate_plate([ts.Ply(ply, 0.005, 0.39), ts.Ply(ply, 0.003, -0.7)])
    section = ts.prepare(law)
    shell = ts.Shell(surface=ts.Cylinder(1.2, 2.0), section=section, elements=8)
    model = ts.Assembly({"c": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    case = ts.Case(name="torsion coupling", pressure=1.0e4, caps=True)
    s = model.solve(case)
    assert abs(s.displacements[-1, 2]) > 1.0e-8
    op = FourierTangent(s)
    m = model._mesh
    np.testing.assert_allclose(op.band(0), s._tangent, rtol=1.0e-11, atol=1.0e-5)
    rng = np.random.default_rng(89)
    for n in (1, 2, 7):
        perturb = rng.normal(size=m.size) + 1j * rng.normal(size=m.size)
        perturb[op.constraints(n).fixed] = 0.0
        expected = 0.5 * float(np.vdot(perturb, multiply(op.band(n), perturb)).real)
        local = np.einsum("eqijk,ek->eqij", m.shape, perturb[m.indices])
        base = np.einsum("eqijk,ek->eqij", m.shape, s._q[m.indices])
        base = np.concatenate((base, np.zeros_like(base)), axis=-2)
        wave = np.concatenate((local, 1j * n * local[:, :, :2], -n * n * local[:, :, :1]), axis=-2)

        def energy(field):
            eta, dv = measures(field, m.reference)
            return np.sum(
                m.weights * (0.5 * np.sum((eta @ section.abd) * eta, axis=-1) - case.pressure * dv)
            )

        # Integrate in real physical angles, without constructing any modal
        # Hessian. Half the complex quadratic form is the angular mean.
        h = 2.0e-6
        angles = np.arange(32) * 2 * np.pi / 32
        d = np.real(wave[None, ...] * np.exp(1j * n * angles)[:, None, None, None, None])
        measured = (energy(base + h * d) + energy(base - h * d) - 64 * energy(base)) / (32 * h * h)
        assert measured == pytest.approx(expected, rel=1.0e-7)


def test_sphere_bracket_and_modes_have_opposite_work():
    model = sphere(64)
    p = 22.0
    result = model.buckling(
        ts.Case(name="vacuum", pressure=-p), orders=range(45, 56), intervals=3, rtol=1.0e-4
    )
    classical = 2 * 10.6e6 * (0.2 / 165.0) ** 2 / np.sqrt(3 * (1 - 0.33**2))
    assert result.status == "bracketed"
    assert result.factor is not None and result.upper is not None
    assert result.factor * p == pytest.approx(classical, rel=0.002)
    assert result.upper - result.lower <= 1.0e-4 * result.upper
    assert result.modes and result.upper_state is not None
    for mode in result.modes:
        assert mode.lower_work > 0.0 > mode.upper_work
        assert mode.residual < 1.0e-9
        np.testing.assert_allclose(mode.at(np.pi / mode.order), -mode.at(0.0), atol=1.0e-13)
        np.testing.assert_allclose(mode.at([0.0, 1.0])[:, [0, -1]], 0.0, atol=1.0e-14)
    assert result.lower_state.stability(orders=result.orders).positive_definite
    assert result.upper_state.stability(orders=result.orders).nonpositive == tuple(
        mode.order for mode in result.modes
    )


def test_smooth_pole_regularization_and_order_zero_tangent():
    from tensyl.shells.system.fourier import FourierTangent

    model = sphere()
    solution = model.solve(ts.Case(name="light pressure", pressure=1.0))
    op = FourierTangent(solution)
    assert not op.unstable(range(24))
    # Order two may leave a Cartesian first derivative at either pole.
    constrained = op.constraints(2)
    full = constrained.expand(np.ones(model._mesh.size, dtype=complex)).reshape(-1, 6)
    np.testing.assert_allclose(full[[0, -1], 5], [1j, -1j], atol=1.0e-14)
    assert np.all(full[[0, -1], 0] == 0.0)
    assert np.all(full[[0, -1], 2] == 0.0)
    with pytest.raises(ValueError, match="unique"):
        solution.stability(orders=[1, 1])
    with pytest.raises(ValueError, match="nonnegative"):
        solution.stability(orders=[-2])


def test_pressure_preload_and_no_crossing_report():
    model = sphere()
    path = ts.Case(name="external", pressure=-10.0)
    preload = ts.Case(name="internal", pressure=2.0)
    result = model.buckling(path, preload=preload, orders=[0, 1, 2, 46], intervals=2)
    assert result.status == "no_loss_sampled" and result.factor is None
    assert result.order is None and result.upper_state is None and not result.modes
    assert result.lower_state.case.pressure == -8.0
    assert len(result.samples) == 3
    assert result.max_residual == max(result.solve_residuals) <= result.tolerance
    assert len(result.solve_residuals) == len(result.samples)
    trial = model.buckling(path, preload=preload, orders=[0], intervals=2, tolerance=1e-8)
    assert trial.tolerance == 1e-8 and trial.max_residual <= trial.tolerance
    with pytest.raises(ValueError, match="tolerance"):
        model.buckling(path, orders=[1], tolerance=1.0)
    with pytest.raises(ValueError, match="Preload"):
        model.buckling(path, preload=ts.Case(name="overload", pressure=-23.0), orders=range(44, 54))
    with pytest.raises(ValueError, match="nonzero"):
        model.buckling(ts.Case(name="zero"), orders=[0])
    with pytest.raises(ValueError, match="nonlinear"):
        model.solve(path, geometry="linear").stability(orders=[0])


def test_free_tilt_is_not_silently_suppressed_under_dead_load():
    s = ts.prepare(ts.Skin(thickness=0.005, material=ts.IsotropicMaterial(70.0e9, 0.3)))
    m = ts.Assembly({"b": ts.Shell(surface=ts.Cylinder(0.5, 1.0), section=s, elements=8)})
    state = m.prepare(start=ts.Edge(), end=ts.Edge()).solve(
        ts.Case(name="axial", axial_force=-1000.0)
    )
    with pytest.raises(ValueError, match="tilt"):
        state.stability(orders=[1])


def test_axial_compression_with_and_without_a_held_pressure():
    """Compare the unpressurized pinned diaphragm with the classical long cylinder."""
    material = ts.IsotropicMaterial(E=70.0e9, nu=0.0)
    thickness = 0.003
    shell = ts.Shell(
        surface=ts.Cylinder(0.5, 1.0),
        section=ts.prepare(ts.Skin(thickness=thickness, material=material)),
        elements=64,
    )
    model = ts.Assembly({"shell": shell}).prepare(
        start=ts.Edge(axial=True, radial=True, circumferential=True),
        end=ts.Edge(radial=True, circumferential=True),
    )
    classical = 2 * np.pi * material.E * thickness**2 / np.sqrt(3 * (1 - material.nu**2))
    compression = ts.Case(name="compression", axial_force=-1.11 * classical, caps=True)
    empty = model.buckling(compression, orders=range(40), intervals=4)
    assert empty.factor is not None
    # The thin infinite-cylinder reference omits finite ends and prebuckling motion.
    assert empty.factor * 1.11 == pytest.approx(1.0, rel=0.02)
    assert empty.order == 12
    full = model.buckling(
        compression,
        preload=ts.Case(name="pressurized", pressure=50_000, caps=True),
        orders=range(40),
        intervals=4,
    )
    assert full.upper_state is not None and full.lower_state.case.pressure == 50_000
    assert full.upper_state.case.pressure == 50_000 and full.order == 11
    # This is a fixture-specific result. The pressure preload is held constant.
    assert full.upper_state.case.axial_force == pytest.approx(-0.985 * classical, rel=0.002)


def test_real_rephasing_preserves_full_complex_work_and_rejects_arbitrary_coupling():
    from tensyl.shells.system.band import multiply
    from tensyl.shells.system.fourier import FourierTangent, positive, real_band, real_coefficients

    metal = ts.IsotropicMaterial(E=70e9, nu=0.33)
    wall = ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.027,
        side="inward",
        material=metal,
        stringers=ts.Ribs(width=0.002, pitch=0.1),
        rings=ts.Ribs(width=0.002, pitch=0.15),
    )
    part = ts.Shell(surface=ts.Cylinder(2.0, 4.0), section=ts.prepare(wall), elements=32)
    model = ts.Assembly({"c": part}).prepare(
        start=ts.Edge(axial=True, radial=True, circumferential=True),
        end=ts.Edge(radial=True, circumferential=True),
    )
    sol = model.solve(ts.Case(name="external", pressure=-48_000.0, caps=True))
    op = FourierTangent(sol)
    real = real_coefficients(op.coefficients)
    assert real is not None
    v = np.random.default_rng(1953).normal(size=model._mesh.size)
    phase = np.tile([1, 1, 1, 1, 1j, 1j], len(v) // 6)
    for n in (1, 2, 3, 7, 21, 120):
        real_action = multiply(real_band(real, n, op.constraints(n)), v)
        expected = phase.conj() * multiply(op.band(n), phase * v)
        np.testing.assert_allclose(real_action, expected, rtol=1e-12, atol=1e-5)
    direct = tuple(n for n in range(41) if not positive(op.band(n)))
    assert direct and op.unstable(range(41)) == direct
    for k, i in [(0, 4), (3, 1)]:
        perturbed = op.coefficients.copy()
        perturbed[k, i, 0] = 1.0e-50
        assert real_coefficients(perturbed) is None


def test_compiled_band_solves_and_failed_pivots():
    from tensyl.shells.system import cholesky

    rhs = np.array([2.0, 1.0, 4.0])
    band = np.array([[3.0, 1.0], [4.0, -1.0], [3.0, 0.0]])
    expected = np.linalg.solve([[3, 1, 0], [1, 4, -1], [0, -1, 3]], rhs)
    solution = rhs.copy()
    assert cholesky.factor(band) == 0
    cholesky.solve(band, solution)
    np.testing.assert_allclose(solution, expected)
    band = np.array([[0.0, 1.0], [4.0, -1.0], [3.0, 0.0]])
    assert cholesky.factor(band.copy()) == 1
    assert cholesky.factor_complex(band.astype(complex)) == 1
    solution = rhs.copy()
    assert cholesky.pivoted(band, solution) == 0
    np.testing.assert_allclose(solution, np.linalg.solve([[0, 1, 0], [1, 4, -1], [0, -1, 3]], rhs))
    assert cholesky.pivoted(np.zeros_like(band), rhs.copy()) > 0
    with pytest.raises(ValueError, match="contiguous band"):
        cholesky.factor(band.astype(np.float32))
    with pytest.raises(ValueError, match="contiguous band"):
        cholesky.factor(np.asfortranarray(band))
    with pytest.raises(ValueError, match="right-hand side"):
        cholesky.solve(band, rhs[:2])


@pytest.mark.parametrize("powers", [5, 7])
@pytest.mark.parametrize("twist", [False, True])
def test_compiled_scan_matches_constrained_polynomials(powers, twist):
    from tensyl.shells.system import fourier, order_scan

    model = sphere(4)
    case = ts.Case(name="external", pressure=-100.0)
    mesh = model._mesh
    rng = np.random.default_rng(135)
    n = mesh.size
    width = model._band.width
    orders = (0, 1, 2, 3, 4, 10)
    restrictions = order_scan.constraints(model, (case,), orders)
    band = rng.normal(size=(powers, width, n))
    for k in range(powers):
        band[k] /= 4**k
        for d in range(width):
            band[k, d, n - d :] = 0
            if not twist:
                same = mesh.azimuthal[d:] == mesh.azimuthal[: n - d]
                band[k, d, : n - d][same == bool(k % 2)] = 0
    band[0, 0] += 20
    band[1::2, 0] = 0
    checked = np.empty(len(orders), bool)
    for scale in (0.0, 0.3, 0.6, 1.0, 2.0):
        trial = band.copy()
        trial[0, 0] -= 20 * scale
        expected = fourier.nonpositive(
            trial, orders, lambda i: fourier.restriction(model, case, i), mesh.azimuthal
        )
        assert not order_scan.scan(trial.transpose(0, 2, 1).copy(), restrictions, 0, checked)
        assert tuple(np.array(orders)[checked]) == expected
    band[0, 0, 10] = np.nan
    assert order_scan.scan(band.transpose(0, 2, 1).copy(), restrictions, 0, checked)
