"""Check each frozen JAX derivative against the solver before assembly."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

pytest.importorskip("jax")
pytest.importorskip("numba")

import jax

from tensyl.shells.analysis import _modal_gradient
from tensyl.shells.element import energy, harmonics, kernel
from tensyl.shells.element.kinematics import measures
from tensyl.shells.system import ring_motion
from tensyl.study.drawing import mechanics
from tensyl.study.drawing.node_motion import node_maps, node_second
from tests import jax_reference


@pytest.fixture
def rng():
    return np.random.default_rng(1343)


@pytest.fixture
def elements(rng):
    """Two curved elements with coupling, thermal stress and graded pressure on an offset skin."""
    shape = rng.normal(size=(2, 3, 3, 3, 12))
    angle = rng.uniform(-1, 1, (2, 3))
    ref = np.stack(
        (
            rng.uniform(1, 2, angle.shape),
            np.cos(angle),
            np.sin(angle),
            rng.normal(size=angle.shape),
            np.full(angle.shape, 0.013),
            rng.uniform(0, 2, angle.shape),
        ),
        axis=-1,
    )
    weights = rng.uniform(0.1, 1, angle.shape)
    matrix = rng.normal(size=(2, 6, 6))
    abd = matrix @ matrix.swapaxes(1, 2) + np.eye(6)
    offset = rng.normal(size=(2, 6))
    pressure = rng.normal(size=(2, 2))
    return shape, ref, weights, abd, offset, pressure


def compare(reference, current):
    assert isinstance(reference, np.ndarray)
    assert_allclose(reference, np.asarray(current), rtol=1e-14, equal_nan=False, strict=True)


def check_operator(reference, current):
    """Scale cancellation errors by the largest entry of this operator."""
    assert_allclose(
        current, reference, rtol=0, atol=1e-13 * abs(reference).max(), equal_nan=False, strict=True
    )


@pytest.fixture(params=["uniform", "graded"])
def loaded(request, elements):
    shape, ref, weights, abd, offset, pressure = elements
    if request.param == "uniform":
        return shape, ref[..., :4], weights, abd, offset, pressure[:, 0]
    return elements


def states(count, offset_surface, slope):
    """Curved, coupled walls with angular derivatives, thermal stress and signed pressure."""
    rng = np.random.default_rng(2165)
    for _ in range(count):
        angle = rng.uniform(0, 2 * np.pi)
        ref = [rng.uniform(0.4, 2), np.cos(angle), np.sin(angle), rng.normal()]
        if offset_surface:
            ref.append(offset_surface)
        p = rng.normal()
        if slope:
            ref.append(rng.uniform(-2, 2))
            p = np.array([p, slope])
        matrix = rng.normal(size=(6, 6))
        abd = matrix @ matrix.T + np.eye(6)
        yield rng.uniform(-0.2, 0.2, 18), np.array(ref), abd, rng.normal(size=6), p


def evaluate(x, ref, abd, load, p):
    ref, p = energy.normalize(ref, p)
    g = np.full_like(x, np.nan)
    H = np.full((18, 18), np.nan, dtype=x.dtype)
    energy.hessian(x, ref, abd, load, p, g, H)
    return g, H


@pytest.mark.parametrize("offset_surface", [0.0, 0.013])
@pytest.mark.parametrize("slope", [0.0, 0.7])
def test_energy_matches_jax(offset_surface, slope):
    for x, ref, abd, load, p in states(40, offset_surface, slope):
        g, H = evaluate(x, ref, abd, load, p)
        force = np.full_like(g, np.nan)
        point, pressure = energy.normalize(ref, p)
        energy.gradient(x, point, abd, load, pressure, force)
        expected = jax_reference.energy_gradient(x, ref, abd, load, p)
        tangent = jax_reference.energy_hessian(x, ref, abd, load, p)
        assert_allclose(g, expected, rtol=0, atol=1e-13 * abs(g).max())
        assert_allclose(force, expected, rtol=0, atol=1e-13 * abs(g).max())
        assert_allclose(H, tangent, rtol=0, atol=1e-13 * abs(H).max())


def test_normalize_two_elements(elements):
    # Five columns can mean an offset or an axial station. Two elements
    # with one pressure each can also look like a pair of coefficients.
    _, ref, _, _, _, pressure = elements
    surface, uniform = energy.normalize(ref[..., :5], pressure[:, 0])
    np.testing.assert_array_equal(surface[..., :5], ref[..., :5])
    np.testing.assert_array_equal(surface[..., 5], 0)
    np.testing.assert_array_equal(uniform[:, 0], pressure[:, 0])
    np.testing.assert_array_equal(uniform[:, 1], 0)
    station, graded = energy.normalize(ref[..., [0, 1, 2, 3, 5]], pressure)
    np.testing.assert_array_equal(station[..., 4], 0)
    np.testing.assert_array_equal(station[..., 5], ref[..., 5])
    np.testing.assert_array_equal(graded, pressure)


def test_unloaded_sphere_has_no_false_moment():
    # Unit sphere at r = 0.8. At this scale, subtracting the two unit
    # normals directly leaves almost no significant digits in curvature.
    args = np.array([0.8, 0.8, 0.6, -1.0]), np.eye(6), np.zeros(6), 0.0
    _, H = evaluate(np.zeros(18), *args)
    g, _ = evaluate(np.full(18, 1e-14), *args)
    assert_allclose(g / 1e-14, H @ np.ones(18), rtol=1e-6, atol=1e-6)


def test_complex_step_gives_third_derivative(rng):
    x, *args = next(states(1, 0.013, 0.7))
    v = rng.normal(size=18)
    third = np.empty(18)
    for i in range(18):
        trial = x.astype(complex)
        trial[i] += 1e-30j
        _, H = evaluate(trial, *args)
        third[i] = (v @ H @ v).imag / 1e-30
    expected = jax_reference.energy_third(x, v, *args)
    assert_allclose(third, expected, rtol=0, atol=1e-13 * abs(expected).max())


def test_complex_step_in_stiffness_thermal_load_and_pressure(rng):
    # Force and tangent are linear in these inputs at fixed displacement.
    x, ref, abd, load, p = next(states(1, 0.013, 0.7))
    matrix = rng.normal(size=(6, 6))
    changes = matrix + matrix.T, rng.normal(size=6), rng.normal(size=2)
    trial = [a + 1e-30j * da for a, da in zip((abd, load, p), changes, strict=True)]
    g, H = evaluate(x.astype(complex), ref, *trial)
    force = np.full_like(g, np.nan)
    energy.gradient(x.astype(complex), ref, *trial, force)
    expected = jax_reference.energy_gradient(x, ref, *changes)
    tangent = jax_reference.energy_hessian(x, ref, *changes)
    assert_allclose(g.imag / 1e-30, expected, rtol=0, atol=1e-13 * abs(expected).max())
    assert_allclose(force.imag / 1e-30, expected, rtol=0, atol=1e-13 * abs(expected).max())
    assert_allclose(H.imag / 1e-30, tangent, rtol=0, atol=1e-13 * abs(tangent).max())


def test_energy_derivatives(rng, elements):
    _, ref, _, abd, offset, pressure = elements
    args = ref[0, 0], abd[0], offset[0], pressure[0]
    x = rng.uniform(-0.2, 0.2, 18)
    v = rng.normal(size=18)

    def point(y, *data):
        return kernel.energy_density(y.reshape(6, 3), *data)

    gradient = jax.jit(jax.grad(point))
    hessian = jax.jit(jax.hessian(point))
    third = jax.jit(jax.grad(lambda y, w, *data: w @ jax.hessian(point)(y, *data) @ w))
    with jax.enable_x64():
        compare(jax_reference.energy_gradient(x, *args), gradient(x, *args))
        compare(jax_reference.energy_hessian(x, *args), hessian(x, *args))
        compare(jax_reference.energy_third(x, v, *args), third(x, v, *args))


def test_order_zero_and_modal_coefficients(rng, loaded):
    q = rng.normal(scale=0.01, size=(2, 12))
    before = jax.config.x64_enabled
    force, tangent = jax_reference.order_zero(q, *loaded)
    f, K = kernel.derivatives(q, *loaded)
    check_operator(force, f)
    check_operator(force, kernel.residual(q, *loaded))
    check_operator(tangent, K)
    check_operator(jax_reference.modal(q, *loaded), kernel.modal_coefficients(q, *loaded))
    assert jax.config.x64_enabled == before


@pytest.mark.parametrize("rule", ["mean", "fixed", "variable"])
def test_coupled_elements_and_initial_stress(rng, loaded, rule):
    shape, ref, weights, abd, offset, pressure = loaded
    angles = np.arange(7) * (2 * np.pi / 7)
    if rule == "variable":
        angles = angles + rng.uniform(-0.5, 0.5, (*weights.shape, 1))
    if rule != "mean":
        weights = weights[..., None] * rng.uniform(0.01, 0.25, (*weights.shape, 7))
    phi = harmonics.basis((0, 2), angles)
    q = rng.normal(scale=0.01, size=(2, 12 * phi.shape[-1]))
    v = rng.normal(size=q.shape)
    args = (shape, ref, weights, abd, offset, pressure, phi)
    force, tangent = jax_reference.coupled(q, *args)
    f, K = harmonics.derivatives(q, *args)
    check_operator(force, f)
    check_operator(force, harmonics.residual(q, *args))
    check_operator(tangent, K)
    check_operator(jax_reference.product(q, v, *args), harmonics.product(q, v, *args))
    check_operator(jax_reference.meridian_blocks(q, *args), harmonics.meridian_blocks(q, *args))

    # Hold the first-order stress fixed in the geometric stiffness. Each
    # meridian and angle sees its own value, even with a uniform section.
    value = np.einsum("eqijv,evk->eqijk", shape, q.reshape(2, 12, -1))
    field = harmonics.fields(value[:, :, None], phi, np)
    strain = measures(1e-24j * field, ref[:, :, None, :4])[0].imag / 1e-24
    stress = np.einsum("eij,eqaj->eqai", abd, strain) - offset[:, None, None]
    frozen = (np.zeros_like(q), shape, ref, weights, np.zeros_like(abd), -stress, pressure, phi)
    initial = jax_reference.initial_blocks(q, *args)
    check_operator(initial, harmonics.meridian_blocks(*frozen))


@pytest.fixture
def ring_info(rng):
    angle = rng.uniform(-np.pi, np.pi, 40)
    radius = rng.uniform(0.8, 2.0, 40)
    offset = rng.uniform(-0.2, 0.2, 40)
    return np.column_stack((radius, offset, np.cos(angle), np.sin(angle)))


def check_motion(f, J, H, motion, jacobian, hessian):
    for actual, expected in ((f, motion), (J, jacobian), (H, hessian)):
        assert_allclose(actual, expected, rtol=0, atol=1e-12, equal_nan=False, strict=True)
    assert_allclose(H, H.swapaxes(-1, -2), rtol=0, atol=1e-13, equal_nan=False)


def test_ring_motion(rng, ring_info):
    info = ring_info
    z = rng.normal(scale=0.1, size=(40, 13))
    z[:, 3] = rng.uniform(-0.5, 0.5, 40)
    load = rng.normal(size=(40, 6))
    motion, jacobian = jax_reference.ring_motion(z, info)
    f, J = ring_motion.maps(z, info)
    H = ring_motion.second(z, info, load)
    check_motion(f, J, H, motion, jacobian, jax_reference.ring_second(z, info, load))
    for i in range(len(z)):
        value = np.full(6, np.nan)
        gradient = np.full(13, np.nan)
        ring_motion.endpoint_motion(z[i], info[i], value)
        ring_motion.pullback(z[i], info[i], load[i], gradient)
        assert_allclose(value, motion[i], rtol=0, atol=1e-12)
        assert_allclose(gradient, jacobian[i].T @ load[i], rtol=0, atol=1e-12)


def test_drawing_law_and_linear_strain(rng, elements):
    _, ref, _, abd, offset, pressure = elements
    q = rng.normal(scale=0.01, size=(2, 18))
    ref = ref[:, 0, :4]
    pressure = pressure[:, 0]
    force, K = mechanics._law(q, ref, abd, offset, pressure)
    applied, elastic = mechanics._law(q, ref, abd, offset, pressure, linear=True)
    strain = mechanics._linear(q.reshape(-1, 6, 3), ref)
    for i, field in enumerate(q):
        args = (ref[i], abd[i], offset[i], pressure[i])
        zero = np.zeros_like(field)
        check_operator(jax_reference.energy_gradient(field, *args), force[i])
        check_operator(jax_reference.energy_hessian(field, *args), K[i])
        check_operator(jax_reference.energy_gradient(zero, *args), applied[i])
        check_operator(
            jax_reference.energy_hessian(zero, ref[i], abd[i], np.zeros(6), 0.0), elastic[i]
        )
        with jax.enable_x64():
            _, eta = jax.jvp(
                lambda x, r=ref[i]: jax_reference.measures(x.reshape(6, 3), r, xp=jax.numpy)[0],
                (zero,),
                (field,),
            )
        check_operator(np.asarray(eta), strain[i])


def test_drawing_node_motion(rng, ring_info):
    info = np.column_stack((ring_info, rng.uniform(0, 2 * np.pi, 40)))
    z = rng.normal(scale=0.1, size=(40, 23))
    z[:, 9] = rng.uniform(-0.5, 0.5, 40)
    load = rng.normal(size=(40, 12))
    motion, jacobian = jax_reference.node_motion(z, info)
    f, J = node_maps(z, info)
    H = node_second(z, info, load)
    check_motion(f, J, H, motion, jacobian, jax_reference.node_second(z, info, load))


def test_modal_work_and_slopes(rng, elements):
    shape, ref, weights, abd, offset, pressure = elements
    q = rng.normal(scale=0.01, size=(2, 12))
    v = rng.normal(size=(2, 2, 12))
    D = rng.normal(size=(2, 2, 6, 12))
    A = rng.normal(size=D.shape)
    args = (q, abd, offset, pressure, v, shape, ref, weights, 3.0, D, A)
    (work, scale), slopes = jax_reference.modal_work(*args)
    with jax.enable_x64():
        (W, magnitude), derivatives = _modal_gradient._gradient(*args)
    compare(work, W)
    compare(scale, magnitude)
    for slope, derivative in zip(slopes, derivatives, strict=True):
        compare(slope, derivative)
