"""Derivative of the signed modal work on an axisymmetric equilibrium."""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

from tensyl.shells.element.joint import slope_correction
from tensyl.shells.element.kernel import energy_density


def _work(q, abd, offset, pressure, v, shape, ref, weights, n, D, A):
    """Work of one complex mode, held fixed during differentiation.

    The two real columns of v are the real and imaginary parts. Summing
    their work gives twice the azimuthal mean for n>0. The common normal
    constraint adds the force acting through its second variation.
    """
    vr, vi = v

    def physical(z):
        def value(a):
            return jnp.einsum("qijk,k->qij", shape, a)

        y = D @ z
        correction = slope_correction(y)

        def change(du):
            def first(point):
                return jax.jvp(slope_correction, (point,), (du,))[1]

            return jax.jvp(first, (y,), (du,))

        br, cr = change(D @ vr - n * (A @ vi))
        bi, ci = change(D @ vi + n * (A @ vr))

        # Add normal corrections in the two meridional slope slots.
        def slope(x):
            return jnp.pad(x[:, None], ((0, 0), (3, 2))).reshape(12)

        base = value(z + slope(correction))
        r = value(vr + slope(br))
        i = value(vi + slope(bi))
        second = value(slope(cr + ci))
        zero = jnp.zeros_like(base)
        return (
            jnp.concatenate((base, zero), axis=1),
            jnp.concatenate((r, -n * i[:, :2], -n * n * r[:, :1]), axis=1),
            jnp.concatenate((i, n * r[:, :2], -n * n * i[:, :1]), axis=1),
            jnp.concatenate((second, zero), axis=1),
        )

    field, r, i, second = physical(q)

    def energy(a):
        return jnp.dot(weights, energy_density(a, ref, abd, offset, pressure))

    gradient = jax.grad(energy)
    g, hr = jax.jvp(gradient, (field,), (r,))
    _, hi = jax.jvp(gradient, (field,), (i,))
    work = jnp.vdot(r, hr) + jnp.vdot(i, hi) + jnp.vdot(g, second)
    reference = jnp.sum(abs(r * hr) + abs(i * hi) + abs(g * second))
    return work, reference


_axes = (0, 0, 0, 0, 0, 0, 0, 0, None, 0, 0)
_gradient = jax.jit(
    jax.vmap(jax.value_and_grad(_work, argnums=(0, 1, 2, 3), has_aux=True), in_axes=_axes)
)
_integrate = jax.jit(jax.vmap(_work, in_axes=_axes))


def _arguments(state, order, amplitude, *, gradient=False):
    model = state.model
    m = model._mesh
    D = np.zeros((len(m.indices), 2, 6, 12))
    A = np.zeros_like(D)
    if m.joints:
        D[m.joints.elements] = m.joints.D
        A[m.joints.elements] = m.joints.A
    shape, ref, weights, abd, offset, pressure = model._args(state.case, 1.0, gradient=gradient)
    v = amplitude[m.indices]
    return (
        state._q[m.indices],
        abd,
        offset,
        pressure,
        np.stack((v.real, v.imag), axis=1),
        shape,
        ref,
        weights,
        float(order),
        D,
        A,
    )


def element_work(state, order, amplitude):
    """Evaluate both phases at the integration points without assembling a band."""
    with jax.enable_x64():
        terms, scale = _integrate(*_arguments(state, order, amplitude))
        return float(np.asarray(terms).sum()), float(np.asarray(scale).sum())


def work_gradient(state, order, amplitude, *, gradient=False):
    """Return W and its derivatives with respect to q, C, thermal load and pressure."""
    model = state.model
    with jax.enable_x64():
        (values, _), g = _gradient(*_arguments(state, order, amplitude, gradient=gradient))
        dq, dC, dT, dp = (np.asarray(x, dtype=float) for x in g)
    return float(np.asarray(values).sum()), model._band.scatter(dq), dC, dT, np.sum(dp, axis=0)
