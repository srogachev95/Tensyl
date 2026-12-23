"""Real sine and cosine trial functions and projection of shell energy."""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

from tensyl.shells._kernel import _density


def basis(orders, theta):
    """Value and two angular derivatives of 1, cos nθ, sin nθ, ..."""
    n = np.asarray(orders[1:], float)
    angle = np.asarray(theta)[..., None] * n
    c, s = np.cos(angle), np.sin(angle)
    phi = np.zeros(angle.shape[:-1] + (3, 1 + 2 * len(n)))
    phi[..., 0, 0] = 1.0
    phi[..., 0, 1::2] = c
    phi[..., 0, 2::2] = s
    phi[..., 1, 1::2] = -n * s
    phi[..., 1, 2::2] = n * c
    phi[..., 2, 1::2] = -n * n * c
    phi[..., 2, 2::2] = -n * n * s
    return phi


def fields(value, phi, xp):
    """Combine value, meridian slope and second derivative in physical angle.

    value ends in (3, 3, waves). phi ends in (3, waves). The returned
    field ends in the six derivative rows expected by measures().
    """
    return xp.concatenate(
        [
            xp.einsum("...ijk,...k->...ij", value, phi[..., 0, :]),
            xp.einsum("...ijk,...k->...ij", value[..., :2, :, :], phi[..., 1, :]),
            xp.einsum("...ijk,...k->...ij", value[..., :1, :, :], phi[..., 2, :]),
        ],
        axis=-2,
    )


def _potential(q, shape, ref, weights, abd, offset, pressure, phi):
    dofs = q.reshape((12, phi.shape[-1]))
    value = jnp.einsum("qijv,vk->qijk", shape, dofs)
    field = fields(value[:, None], phi, jnp)
    density = _density(field, ref[:, None, :], abd, offset, pressure)
    return jnp.dot(weights, jnp.mean(density, axis=1))


_force = jax.grad(_potential)
_hessian = jax.vmap(
    jax.vmap(jax.hessian(_density), in_axes=(0, None, None, None, None)),
    in_axes=(0, 0, None, None, None),
)


def _local(q, shape, ref, weights, abd, offset, pressure, phi):
    dofs = q.reshape((12, phi.shape[-1]))
    value = jnp.einsum("qijv,vk->qijk", shape, dofs)
    field = fields(value[:, None], phi, jnp)
    H = _hessian(field, ref, abd, offset, pressure).reshape((len(ref), len(phi), 18, 18))
    F = shape.reshape((-1, 9, 12))
    # Differentiate the physical 18 entries once. Integrate the meridian
    # products before projecting each pair of angular derivatives. This
    # keeps high-dimensional nodal derivatives out of the JAX trace.
    n = phi.shape[-1]
    K = 0.0
    for i, (a, s) in enumerate([(0, 9), (9, 6), (15, 3)]):
        for j, (b, t) in enumerate([(0, 9), (9, 6), (15, 3)][: i + 1]):
            h = H[..., a : a + s, b : b + t]
            left = F[:, None, :s, :].swapaxes(-1, -2)
            v = jnp.sum((left @ h @ F[:, None, :t, :]) * weights[:, None, None, None], axis=0)
            projection = phi[:, i, :, None] * phi[:, j, None, :]
            elem = jnp.einsum("amn,aij->imjn", projection, v).reshape((n * 12, n * 12))
            K = K + (elem if i == j else elem + elem.T)
    return _force(q, shape, ref, weights, abd, offset, pressure, phi), K / len(phi)


_response = jax.jit(jax.vmap(_local, in_axes=(0, 0, 0, 0, 0, 0, 0, None)))
_residual = jax.jit(jax.vmap(_force, in_axes=(0, 0, 0, 0, 0, 0, 0, None)))


def derivatives(q, shape, ref, weights, abd, offset, pressure, phi):
    """Evaluate all harmonics at once using the same pressure potential as order zero."""
    with jax.enable_x64():
        F, H = _response(q, shape, ref, weights, abd, offset, pressure, phi)
        return np.asarray(F), np.asarray(H)


def residual(q, shape, ref, weights, abd, offset, pressure, phi):
    with jax.enable_x64():
        return np.asarray(_residual(q, shape, ref, weights, abd, offset, pressure, phi))


def _product(q, v, shape, ref, weights, abd, offset, pressure, phi):
    def action(x):
        return _force(x, shape, ref, weights, abd, offset, pressure, phi)

    return jax.jvp(action, (q,), (v,))[1]


_apply = jax.jit(jax.vmap(_product, in_axes=(0, 0, 0, 0, 0, 0, 0, 0, None)))


def product(q, v, shape, ref, weights, abd, offset, pressure, phi):
    """Local tangent action from a directional derivative of the residual."""
    with jax.enable_x64():
        return np.asarray(_apply(q, v, shape, ref, weights, abd, offset, pressure, phi))
