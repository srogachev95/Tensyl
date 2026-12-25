"""JAX derivatives from Tensyl 4e820f9, before the move to Numba.

Keep these calculations independent of the compiled kernels. Both take the
same strains and pressure volumes from volume_moments. Compare each result
before assembly, so averaging at a shared node cannot mask a difference.
"""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

from tensyl.shells.element.kinematics import volume_moments


def measures(field, reference, *, xp):
    strain, dv, _ = volume_moments(field, reference, xp=xp)
    return strain, dv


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


def _point(x, ref, abd, offset, pressure):
    return energy_density(x.reshape(6, 3), ref, abd, offset, pressure)


_gradient = jax.jit(jax.grad(_point))
_hessian_at_point = jax.jit(jax.hessian(_point))
_third = jax.jit(jax.grad(lambda x, v, *args: v @ jax.hessian(_point)(x, *args) @ v))


def energy_gradient(x, ref, abd, offset, pressure):
    with jax.enable_x64():
        return np.asarray(_gradient(x, ref, abd, offset, pressure))


def energy_hessian(x, ref, abd, offset, pressure):
    with jax.enable_x64():
        return np.asarray(_hessian_at_point(x, ref, abd, offset, pressure))


def energy_third(x, v, ref, abd, offset, pressure):
    """Gradient of vᵀ H(x) v with respect to the 18 field entries."""
    with jax.enable_x64():
        return np.asarray(_third(x, v, ref, abd, offset, pressure))


def _axis_potential(q, shape, reference, weights, abd, offset, pressure):
    # The axisymmetric block includes twist when extension couples to shear.
    value = jnp.einsum("qijk,k->qij", shape, q)
    field = jnp.concatenate((value, jnp.zeros_like(value)), axis=1)
    return jnp.dot(weights, energy_density(field, reference, abd, offset, pressure))


_axis_force = jax.grad(_axis_potential)
_tangent = jax.jacfwd(_axis_force)


def _element(*args):
    return _axis_force(*args), _tangent(*args)


_axis_response = jax.jit(jax.vmap(_element))


def order_zero(q, shape, reference, weights, abd, offset, pressure):
    """Return every 12-vector and consistent tangent in one synchronized call."""
    with jax.enable_x64():
        forces, matrices = _axis_response(q, shape, reference, weights, abd, offset, pressure)
        return np.asarray(forces), np.asarray(matrices)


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


def modal(q, shape, reference, weights, abd, offset, pressure):
    """Return real coefficients H0, H1, ..., H4, with odd powers multiplied by i."""
    with jax.enable_x64():
        return np.asarray(_modal(q, shape, reference, weights, abd, offset, pressure))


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

_response = jax.jit(jax.vmap(_local, in_axes=(0, 0, 0, 0, 0, 0, 0, None)))


def coupled(q, shape, ref, weights, abd, offset, pressure, phi):
    """Evaluate all harmonics at once using the same pressure potential as order zero."""
    with jax.enable_x64():
        kernel = _variable_response if phi.ndim == 5 else _response
        F, H = kernel(q, shape, ref, weights, abd, offset, pressure, phi)
        return np.asarray(F), np.asarray(H)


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


def _integrate(H, shape, weights, phi):
    parts = {}
    for i, j, v in blocks(H, shape, weights, phi):
        parts[i, j] = v
        if i != j:
            parts[j, i] = v.swapaxes(-1, -2)
    rows = [jnp.concatenate([parts[i, j] for j in range(3)], axis=-1) for i in range(3)]
    return jnp.concatenate(rows, axis=-2).reshape(-1, 36, 36)


def _cache(q, shape, ref, weights, abd, offset, p, phi):
    h = hessian(q, shape, ref, abd, offset, p, phi)
    return _integrate(h, shape, weights, phi)


def _kernels(function):
    return (
        jax.jit(jax.vmap(function, in_axes=(0, 0, 0, 0, 0, 0, 0, None))),
        jax.jit(jax.vmap(function)),
    )


_build = _kernels(_cache)


def meridian_blocks(q, shape, ref, weights, abd, offset, pressure, phi):
    with jax.enable_x64():
        kernel = _build[phi.ndim == 5]
        return np.asarray(kernel(q, shape, ref, weights, abd, offset, pressure, phi))


def _resultants(q, shape, ref, abd, offset, phi):
    """S = ABD e'(0) q - S_thermal at the same physical quadrature points."""
    dofs = q.reshape(12, phi.shape[-1])
    value = jnp.einsum("qijv,vk->qijk", shape, dofs)
    field = fields(value[:, None], phi, jnp)
    zero = jnp.zeros_like(field)

    def strains(y):
        return measures(y, ref[:, None, :], xp=jnp)[0]

    eta = jax.jvp(strains, (zero,), (field,))[1]
    return zero, eta @ abd.T - offset


_geometric = jax.vmap(
    jax.vmap(jax.hessian(energy_density), in_axes=(0, None, None, 0, None)),
    in_axes=(0, 0, None, 0, None),
)


def _initial(q, shape, ref, weights, abd, offset, p, phi):
    # The elastic term is already in K. Differentiate S.e - p V
    # with S held fixed, using the same curvature as the nonlinear model.
    zero, stress = _resultants(q, shape, ref[..., :-1] if p.ndim else ref, abd, offset, phi)
    H = _geometric(zero, ref, jnp.zeros_like(abd), -stress, p)
    return _integrate(H.reshape(len(ref), phi.shape[-3], 18, 18), shape, weights, phi)


_initial_blocks = _kernels(_initial)


def initial_blocks(q, shape, ref, weights, abd, offset, pressure, phi):
    """Hold the linear prestress fixed in the second variation."""
    with jax.enable_x64():
        kernel = _initial_blocks[phi.ndim == 5]
        return np.asarray(kernel(q, shape, ref, weights, abd, offset, pressure, phi))


def endpoint_motion(z, info):
    # Rotating cylindrical components (x,r,theta). Align e_theta to the
    # deformed hoop by the shortest rotation, then turn about that hoop.
    R, offset, tx, tr = info
    x, r, h, w, dx, dr, dh, b, e, g, xt, rt, ht = z
    t = jnp.array([xt, rt - h, R + r + ht])
    a, c, d = t / jnp.linalg.norm(t)
    inv = 1 / (1 + d)
    u = jnp.array([1 - a * a * inv, -a * c * inv, -a])
    v = jnp.array([-a * c * inv, 1 - c * c * inv, -c])
    hoop = jnp.array([a, c, d])
    axial = jnp.cos(w) * u + jnp.sin(w) * v
    radial = -jnp.sin(w) * u + jnp.cos(w) * v
    pos = z[:3] + dx * axial + (offset + dr) * radial + dh * hoop - jnp.array([0.0, offset, 0.0])
    s = jnp.sin(w + b)
    f = jnp.cos(w + b)
    tangent = (tx * f - tr * s) * u + (tr * f + tx * s) * v
    # g is the component along the current hoop. e is the stretch in
    # the perpendicular meridian. Rigid-body rotations preserve both.
    j, k, angular = (1 + e) * tangent + g * hoop
    return jnp.array(
        [
            pos[0],
            tx * (j - tx) + tr * (k - tr),
            pos[1],
            tx * (k - tr) - tr * (j - tx),
            pos[2],
            angular,
        ]
    )


def _mapping(z, info):
    return endpoint_motion(z, info), jax.jacfwd(endpoint_motion)(z, info)


def _virtual(z, info, action):
    return jnp.dot(endpoint_motion(z, info), action)


_ring_maps = jax.jit(jax.vmap(_mapping))
_ring_second = jax.jit(jax.vmap(jax.hessian(_virtual)))


def ring_motion(z, info):
    with jax.enable_x64():
        f, J = _ring_maps(z, info)
        return np.asarray(f), np.asarray(J)


def ring_second(z, info, action):
    with jax.enable_x64():
        return np.asarray(_ring_second(z, info, action))


def _node(z, info):
    # Cartesian D, Dθ, Dθθ follow the reference ring. Resolve each in
    # the rotating frame before differentiating the physical end map.
    r, offset, tx, tr, t = info
    c, s = jnp.cos(t), jnp.sin(t)
    R = jnp.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])
    S = jnp.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]])
    a = R @ z[:3]
    da = R @ z[3:6] + S @ a
    dda = R @ z[6:9] + 2 * S @ da - S @ S @ a
    y = jnp.concatenate([a, z[9:10], z[15:19], z[11:13], da])
    dy = jnp.concatenate([da, z[10:11], z[19:23], z[13:15], dda])

    def branch(v):
        x, e, u, b, h, w = endpoint_motion(v, info[:4])
        return jnp.array([[x, u, h], [tx * e - tr * b, tr * e + tx * b, w]])

    v, d = jax.jvp(branch, (y,), (dy,))
    return jnp.stack([v @ R, (d - v @ S.T) @ R], axis=1).ravel()


_node_maps = jax.jit(jax.vmap(lambda z, data: (_node(z, data), jax.jacfwd(_node)(z, data))))
_node_second = jax.jit(jax.vmap(jax.hessian(lambda z, data, f: _node(z, data) @ f)))


def node_motion(z, info):
    with jax.enable_x64():
        f, J = _node_maps(z, info)
        return np.asarray(f), np.asarray(J)


def node_second(z, info, action):
    with jax.enable_x64():
        return np.asarray(_node_second(z, info, action))


def slope_correction(y):
    """Scalar joint relation shared by NumPy assembly and higher JAX derivatives."""
    e, b, g, a, d, z = (y[..., i] for i in range(6))
    return b * e + g * (d - b * a) / (1.0 + z)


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
_work_gradient = jax.jit(
    jax.vmap(jax.value_and_grad(_work, argnums=(0, 1, 2, 3), has_aux=True), in_axes=_axes)
)


def modal_work(q, abd, offset, pressure, v, shape, ref, weights, n, D, A):
    """Element work and scale, then derivatives in q, ABD, thermal load and pressure."""
    with jax.enable_x64():
        (work, scale), slopes = _work_gradient(
            q, abd, offset, pressure, v, shape, ref, weights, n, D, A
        )
        return (np.asarray(work), np.asarray(scale)), tuple(np.asarray(g) for g in slopes)
