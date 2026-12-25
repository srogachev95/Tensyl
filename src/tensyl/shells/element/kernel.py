"""Compiled double-precision element derivatives for the optional solver."""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

from tensyl.shells.element.kinematics import measures, volume_moments


def energy_density(field, reference, abd, offset, pressure):
    # Keep a scalar pressure argument and the smaller reference array
    # for uniform cases. Only the gradient kernel needs the axial coordinate.
    if jnp.ndim(pressure):
        strain, dv, dm = volume_moments(field, reference[..., :-1], x=reference[..., -1], xp=jnp)
        work = pressure[0] * dv + pressure[1] * dm
    else:
        strain, dv = measures(field, reference, xp=jnp)
        work = pressure * dv
    stress = jnp.einsum("ij,...j->...i", abd, strain)
    return jnp.sum(strain * (0.5 * stress - offset), axis=-1) - work


def _potential(q, shape, reference, weights, abd, offset, pressure):
    # The axisymmetric block includes twist when extension couples to shear.
    value = jnp.einsum("qijk,k->qij", shape, q)
    field = jnp.concatenate((value, jnp.zeros_like(value)), axis=1)
    return jnp.dot(weights, energy_density(field, reference, abd, offset, pressure))


_force = jax.grad(_potential)
_tangent = jax.jacfwd(_force)


def _element(*args):
    return _force(*args), _tangent(*args)


_response = jax.jit(jax.vmap(_element))
_residual = jax.jit(jax.vmap(_force))


def derivatives(q, shape, reference, weights, abd, offset, pressure):
    """Return every 12-vector and consistent tangent in one synchronized call."""
    with jax.enable_x64():
        forces, matrices = _response(q, shape, reference, weights, abd, offset, pressure)
        return np.asarray(forces), np.asarray(matrices)


def residual(q, shape, reference, weights, abd, offset, pressure):
    """Use the same residual without forming tangents for rejected trial steps."""
    with jax.enable_x64():
        return np.asarray(_residual(q, shape, reference, weights, abd, offset, pressure))


# A Fourier displacement has angular derivatives i*n and -n². Form the
# local Hessian in the physical field just once and collect powers of n.
_density_hessian = jax.vmap(jax.hessian(energy_density), in_axes=(0, 0, None, None, None))


def _coefficients(q, shape, reference, weights, abd, offset, pressure):
    value = jnp.einsum("qijk,k->qij", shape, q)
    field = jnp.concatenate((value, jnp.zeros_like(value)), axis=1)
    H = _density_hessian(field, reference, abd, offset, pressure).reshape((-1, 18, 18))
    F = shape.reshape((-1, 9, 12))

    def block(i, j):
        starts = (0, 9, 15)
        sizes = (9, 6, 3)
        a, b = starts[i], starts[j]
        h = H[:, a : a + sizes[i], b : b + sizes[j]]
        return jnp.sum(
            weights[:, None, None] * (F[:, : sizes[i], :].swapaxes(1, 2) @ h @ F[:, : sizes[j], :]),
            axis=0,
        )

    w01, w02, w12 = block(0, 1), block(0, 2), block(1, 2)
    return jnp.stack(
        [block(0, 0), w01 - w01.T, block(1, 1) - w02 - w02.T, w12 - w12.T, block(2, 2)]
    )


_modal = jax.jit(jax.vmap(_coefficients))


def modal_coefficients(q, shape, reference, weights, abd, offset, pressure):
    """Return real coefficients H0, H1, ..., H4, with odd powers multiplied by i."""
    with jax.enable_x64():
        return np.asarray(_modal(q, shape, reference, weights, abd, offset, pressure))


_batch = jax.jit(jax.vmap(_response, in_axes=(0, None, None, None, 0, 0, 0)))


def batch_derivatives(q, shape, reference, weights, abd, thermal, pressure):
    """Share quadrature and interpolation over each candidate/case pair."""
    with jax.enable_x64():
        forces, matrices = _batch(q, shape, reference, weights, abd, thermal, pressure)
        return np.asarray(forces), np.asarray(matrices)


_batch_force = jax.jit(jax.vmap(_residual, in_axes=(0, None, None, None, 0, 0, 0)))


def batch_residual(q, shape, reference, weights, abd, thermal, pressure):
    """Physical forces multiplying the second variation of joint rotation."""
    with jax.enable_x64():
        return np.asarray(_batch_force(q, shape, reference, weights, abd, thermal, pressure))


_modal_batch = jax.jit(jax.vmap(_modal, in_axes=(0, None, None, None, 0, 0, 0)))


def batch_modal(q, shape, reference, weights, abd, thermal, pressure):
    """Build one set of polynomial coefficients per updated equilibrium."""
    with jax.enable_x64():
        return np.asarray(_modal_batch(q, shape, reference, weights, abd, thermal, pressure))
