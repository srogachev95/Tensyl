"""Compiled double-precision element derivatives for the optional solver."""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

from tensyl.shells.kinematics import measures


def _density(field, reference, abd, thermal, pressure):
    strain, dv = measures(field, reference, xp=jnp)
    stress = jnp.einsum("ij,...j->...i", abd, strain)
    return jnp.sum(strain * (0.5 * stress - thermal), axis=-1) - pressure * dv


def _potential(q, shape, reference, weights, abd, thermal, pressure):
    # The axisymmetric block includes twist when extension couples to shear.
    value = jnp.einsum("qijk,k->qij", shape, q)
    field = jnp.concatenate((value, jnp.zeros_like(value)), axis=1)
    return jnp.dot(weights, _density(field, reference, abd, thermal, pressure))


_force = jax.grad(_potential)
_tangent = jax.jacfwd(_force)


def _element(*args):
    return _force(*args), _tangent(*args)


_response = jax.jit(jax.vmap(_element))
_residual = jax.jit(jax.vmap(_force))


def derivatives(q, shape, reference, weights, abd, thermal, pressure):
    """Return every 12-vector and consistent tangent in one synchronized call."""
    with jax.enable_x64():
        forces, matrices = _response(q, shape, reference, weights, abd, thermal, pressure)
        return np.asarray(forces), np.asarray(matrices)


def residual(q, shape, reference, weights, abd, thermal, pressure):
    """Use the same residual without forming tangents for rejected trial steps."""
    with jax.enable_x64():
        return np.asarray(_residual(q, shape, reference, weights, abd, thermal, pressure))
