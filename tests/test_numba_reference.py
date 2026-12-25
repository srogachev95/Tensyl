"""Check each frozen JAX derivative against the solver before assembly."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

pytest.importorskip("jax")

import jax

from tensyl.shells.analysis import _modal_gradient, prestress
from tensyl.shells.element import harmonics, kernel
from tensyl.shells.system import action, junction
from tensyl.study.drawing import junctions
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


def test_order_zero_and_modal_coefficients(rng, elements):
    q = rng.normal(scale=0.01, size=(2, 12))
    force, tangent = jax_reference.order_zero(q, *elements)
    f, K = kernel.derivatives(q, *elements)
    compare(force, f)
    compare(tangent, K)
    compare(jax_reference.modal(q, *elements), kernel.modal_coefficients(q, *elements))


def test_coupled_elements_and_initial_stress(rng, elements):
    phi = harmonics.basis((0, 2), np.arange(7) * (2 * np.pi / 7))
    q = rng.normal(scale=0.01, size=(2, 12 * phi.shape[-1]))
    v = rng.normal(size=q.shape)
    args = (*elements, phi)
    force, tangent = jax_reference.coupled(q, *args)
    f, K = harmonics.derivatives(q, *args)
    compare(force, f)
    compare(tangent, K)
    compare(jax_reference.product(q, v, *args), harmonics.product(q, v, *args))
    with jax.enable_x64():
        compare(jax_reference.meridian_blocks(q, *args), action._build[0](q, *args))
        compare(jax_reference.initial_blocks(q, *args), prestress._initial_blocks[0](q, *args))


def test_ring_motion(rng):
    z = rng.normal(scale=0.1, size=(1, 13))
    info = np.array([[1.2, 0.03, 0.8, -0.6]])
    load = rng.normal(size=(1, 6))
    motion, jacobian = jax_reference.ring_motion(z, info)
    with jax.enable_x64():
        f, J = junction._maps(z, info)
        compare(motion, f)
        compare(jacobian, J)
        compare(jax_reference.ring_second(z, info, load), junction._second(z, info, load))


def test_drawing_node_motion(rng):
    z = rng.normal(scale=0.1, size=(1, 23))
    info = np.array([[1.2, 0.03, 0.8, -0.6, 1.3]])
    load = rng.normal(size=(1, 12))
    motion, jacobian = jax_reference.node_motion(z, info)
    with jax.enable_x64():
        f, J = junctions._maps(z, info)
        compare(motion, f)
        compare(jacobian, J)
        compare(jax_reference.node_second(z, info, load), junctions._second(z, info, load))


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
