"""Real sine and cosine trial functions and projection of shell energy."""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

from tensyl.shells.element.kernel import energy_density
from tensyl.shells.element.kinematics import measures


def columns(retained, orders):
    """Columns of a full harmonic vector corresponding to the retained subspace."""
    lookup = {n: i for i, n in enumerate(orders)}
    if not all(n in lookup for n in retained):
        raise ValueError("Include every equilibrium order in the perturbation space.")
    result = [0]
    for n in retained[1:]:
        i = lookup[n]
        result.extend((2 * i - 1, 2 * i))
    return result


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


def response(value, ref, orders, theta, geometry):
    """Strains and full displacement fields at broadcast-compatible physical angles."""

    field = fields(
        value, orders.at(theta) if hasattr(orders, "knots") else basis(orders, theta), np
    )
    if geometry == "linear":
        eta = measures(1.0e-24j * field, ref)[0].imag / 1.0e-24
    else:
        eta = measures(field, ref)[0]
    return eta, field


def _potential(q, shape, ref, weights, abd, offset, pressure, phi):
    dofs = q.reshape((12, phi.shape[-1]))
    value = jnp.einsum("qijv,vk->qijk", shape, dofs)
    field = fields(value[:, None], phi, jnp)
    density = energy_density(field, ref[:, None, :], abd, offset, pressure)
    if weights.ndim == 2:
        return jnp.sum(weights * density)
    return jnp.dot(weights, jnp.mean(density, axis=1))


_force = jax.grad(_potential)
_hessian = jax.vmap(
    jax.vmap(jax.hessian(energy_density), in_axes=(0, None, None, None, None)),
    in_axes=(0, 0, None, None, None),
)


def hessian(q, shape, ref, abd, offset, pressure, phi):
    dofs = q.reshape((12, phi.shape[-1]))
    value = jnp.einsum("qijv,vk->qijk", shape, dofs)
    field = fields(value[:, None], phi, jnp)
    return _hessian(field, ref, abd, offset, pressure).reshape((len(ref), phi.shape[-3], 18, 18))


def blocks(H, shape, weights, phi):
    """Meridian integrals for pairs of angular derivatives of order 0, 1 and 2."""
    F = shape.reshape((-1, 9, 12))
    # Differentiate the physical 18 entries once. Integrate the meridian
    # products before projecting each pair of angular derivatives. This
    # keeps high-dimensional nodal derivatives out of the JAX trace.
    for i, (a, s) in enumerate([(0, 9), (9, 6), (15, 3)]):
        for j, (b, t) in enumerate([(0, 9), (9, 6), (15, 3)][: i + 1]):
            h = H[..., a : a + s, b : b + t]
            left = F[:, None, :s, :].swapaxes(-1, -2)
            products = left @ h @ F[:, None, :t, :]
            if weights.ndim == 1:
                v = jnp.sum(products * weights[:, None, None, None], axis=0)
            else:
                v = products * weights[..., None, None]
                if phi.ndim == 3:
                    v = jnp.sum(v, axis=0)
            yield i, j, (v / len(phi) if weights.ndim == 1 else v)


def _local(q, shape, ref, weights, abd, offset, pressure, phi):
    H = hessian(q, shape, ref, abd, offset, pressure, phi)
    n = phi.shape[-1]
    K = 0.0
    for i, j, v in blocks(H, shape, weights, phi):
        projection = phi[..., i, :, None] * phi[..., j, None, :]
        elem = jnp.einsum("...mn,...ij->imjn", projection, v).reshape((n * 12, n * 12))
        K = K + (elem if i == j else elem + elem.T)
    return _force(q, shape, ref, weights, abd, offset, pressure, phi), K


_variable_response = jax.jit(jax.vmap(_local))
_variable_residual = jax.jit(jax.vmap(_force))
_response = jax.jit(jax.vmap(_local, in_axes=(0, 0, 0, 0, 0, 0, 0, None)))
_residual = jax.jit(jax.vmap(_force, in_axes=(0, 0, 0, 0, 0, 0, 0, None)))


def derivatives(q, shape, ref, weights, abd, offset, pressure, phi):
    """Evaluate all harmonics at once using the same pressure potential as order zero."""
    with jax.enable_x64():
        kernel = _variable_response if phi.ndim == 5 else _response
        F, H = kernel(q, shape, ref, weights, abd, offset, pressure, phi)
        return np.asarray(F), np.asarray(H)


def residual(q, shape, ref, weights, abd, offset, pressure, phi):
    with jax.enable_x64():
        kernel = _variable_residual if phi.ndim == 5 else _residual
        return np.asarray(kernel(q, shape, ref, weights, abd, offset, pressure, phi))


def _product(q, v, shape, ref, weights, abd, offset, pressure, phi):
    def action(x):
        return _force(x, shape, ref, weights, abd, offset, pressure, phi)

    return jax.jvp(action, (q,), (v,))[1]


_variable_apply = jax.jit(jax.vmap(_product))
_apply = jax.jit(jax.vmap(_product, in_axes=(0, 0, 0, 0, 0, 0, 0, 0, None)))


def product(q, v, shape, ref, weights, abd, offset, pressure, phi):
    """Local tangent action from a directional derivative of the residual."""
    with jax.enable_x64():
        kernel = _variable_apply if phi.ndim == 5 else _apply
        return np.asarray(kernel(q, v, shape, ref, weights, abd, offset, pressure, phi))
