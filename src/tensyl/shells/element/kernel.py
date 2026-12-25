"""Compiled double-precision element derivatives for the optional solver."""

from __future__ import annotations

import jax.numpy as jnp
import numpy as np

from tensyl.core.compiled import jit
from tensyl.shells.element import energy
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


@jit(inline="always")
def _interpolate(q, shape, field, N, start):
    # A uniform pressure on the datum does no work on a rigid axial
    # translation. Its order-zero equations need only field entries 1:9.
    for a in range(start, 9):
        value = 0.0
        for j in range(12):
            weight = shape[a // 3, a % 3, j]
            N[a - start, j] = weight
            value += weight * q[j]
        field[a] = value


@jit(inline="always")
def _axis_jacobian(A, B, n, norm, m, ri, G, D, J, stretch):
    # Only u_r, u_theta and the three meridian slopes change the area
    # vector. The last three entries enter through dss alone.
    G[0, 0], G[0, 1] = -A[1] * ri, A[0] * ri
    G[1, 0], G[1, 2] = -A[2] * ri, A[0] * ri
    G[2, 1], G[2, 2] = -B[2], B[1]
    G[3, 0], G[4, 0] = B[2], -B[1]
    for i in range(5):
        stretch[i] = energy._dot(n, G[i])
        for a in range(3):
            D[i, a] = (G[i, a] - n[a] * stretch[i]) / norm
        for a in range(3):
            J[3 + a, i] = energy._dot(m[a], D[i])
    for a in range(3):
        J[0, 2 + a] = A[a]
        J[2, 2 + a] = B[a]
        J[3, 5 + a] = -n[a]
    J[1, 0], J[1, 1] = -B[2] * ri, B[1] * ri
    J[2, 0], J[2, 1] = -A[2] * ri, A[1] * ri
    J[4, 0] += n[1] * ri * ri
    J[4, 1] += n[2] * ri * ri
    J[5, 3] += 2 * n[2] * ri
    J[5, 4] -= 2 * n[1] * ri


@jit(inline="always")
def _axis_force(C, offset, e, J, G, S, g, p, wr, wt, ar, at):
    for a in range(6):
        stress = -offset[a]
        for b in range(6):
            stress += C[a, b] * e[b]
        S[a] = stress
    for i in range(8):
        f = -p * (wr * G[i, 1] + wt * G[i, 2]) if i < 5 else 0.0
        for a in range(6):
            f += S[a] * J[a, i]
        g[i] = f
    g[0] -= 0.5 * p * ar
    g[1] -= 0.5 * p * at


@jit(inline="always")
def _axis_material(C, J, S, ri, CJ, H):
    for a in range(6):
        for j in range(8):
            value = 0.0
            for b in range(6):
                value += C[a, b] * J[b, j]
            CJ[a, j] = value
    for i in range(8):
        for j in range(8):
            value = 0.0
            for a in range(6):
                value += J[a, i] * CJ[a, j]
            H[i, j] = value
    # Membrane part of S times the second variation of strain.
    for i in range(3):
        H[2 + i, 2 + i] += S[0]
    H[0, 0] += S[1] * ri * ri
    H[1, 1] += S[1] * ri * ri
    energy._pair(H, 0, 4, -S[2] * ri)
    energy._pair(H, 1, 3, S[2] * ri)


@jit(inline="always")
def _axis_geometry(H, S, m, n, norm, ri, G, D, stretch, p, wr, wt):
    # Restrict the two variations of n dot m and the pressure flux to
    # the eight columns above. M is the moment-weighted curvature vector.
    M = (
        S[3] * m[0, 0],
        S[3] * m[0, 1] + S[4] * m[1, 1] + S[5] * m[2, 1],
        S[3] * m[0, 2] + S[4] * m[1, 2] + S[5] * m[2, 2],
    )
    normal = energy._dot(n, M)
    for i in range(5):
        left = energy._dot(M, D[i]) / norm
        for j in range(5):
            H[i, j] -= (
                left * stretch[j]
                + stretch[i] * energy._dot(M, D[j]) / norm
                + normal * energy._dot(D[i], D[j])
            )
        for a in range(3):
            energy._pair(H, i, 5 + a, -S[3] * D[i, a])
        energy._pair(H, i, 0, S[4] * ri * ri * D[i, 1] - 0.5 * p * G[i, 1])
        energy._pair(H, i, 1, S[4] * ri * ri * D[i, 2] - 0.5 * p * G[i, 2])
        energy._pair(H, i, 3, 2 * S[5] * ri * D[i, 2])
        energy._pair(H, i, 4, -2 * S[5] * ri * D[i, 1])
    # Mixed variation of the area vector A cross B.
    axial = (M[0] - normal * n[0]) / norm
    radial = (M[1] - normal * n[1]) / norm - p * wr
    hoop = (M[2] - normal * n[2]) / norm - p * wt
    energy._pair(H, 0, 2, radial * ri)
    energy._pair(H, 0, 3, -axial * ri)
    energy._pair(H, 1, 2, hoop * ri)
    energy._pair(H, 1, 4, -axial * ri)


@jit(inline="always")
def _project(N, H, a, na, b, nb, weight, scratch, K):
    """Accumulate one meridian block, N_left.T H_ab N_right."""
    for i in range(na):
        for j in range(12):
            scratch[i, j] = 0.0
        for c in range(nb):
            h = H[a + i, b + c] * weight
            for j in range(12):
                scratch[i, j] += h * N[c, j]
        for k in range(12):
            if N[i, k] != 0.0:
                for j in range(12):
                    K[k, j] += N[i, k] * scratch[i, j]


@jit(inline="always")
def _scatter(N, force, weight, F, count):
    for i in range(count):
        f = weight * force[i]
        for j in range(12):
            F[j] += f * N[i, j]


@jit
def _axis(q, shape, ref, weights, abd, offset, p, F, K):
    N = np.empty((8, 12))
    x = np.zeros(18)
    G = np.zeros((5, 3))
    D = np.empty((5, 3))
    J = np.zeros((6, 8))
    S = np.empty(6)
    stretch = np.empty(5)
    g = np.empty(8)
    H = np.empty((8, 8))
    CJ = np.empty((6, 8))
    scratch = np.empty((8, 12))
    for t in range(len(weights)):
        _interpolate(q, shape[t], x, N, 1)
        r, tx, tr, k = ref[t, :4]
        ri = 1 / r
        y = energy._derivatives(x, ri)
        A, B, ar, at, n, norm, m, e = energy._kinematics(y, tx, tr, k, ri)
        _axis_jacobian(A, B, n, norm, m, ri, G, D, J, stretch)
        wr, wt = 0.5 * (r + x[1]), 0.5 * x[2]
        _axis_force(abd, offset, e, J, G, S, g, p, wr, wt, ar, at)
        _scatter(N, g, weights[t], F, 8)
        if K is not None:
            _axis_material(abd, J, S, ri, CJ, H)
            _axis_geometry(H, S, m, n, norm, ri, G, D, stretch, p, wr, wt)
            _project(N, H, 0, 8, 0, 8, weights[t], scratch, K)


@jit
def _full(q, shape, ref, weights, abd, offset, pressure, F, K):
    x = np.zeros(18)
    g = np.empty(18)
    H = np.empty((18, 18))
    N = np.empty((9, 12))
    scratch = np.empty_like(N)
    for t in range(len(weights)):
        _interpolate(q, shape[t], x, N, 0)
        if K is None:
            energy.gradient(x, ref[t], abd, offset, pressure, g)
        else:
            energy.hessian(x, ref[t], abd, offset, pressure, g, H)
            _project(N, H, 0, 9, 0, 9, weights[t], scratch, K)
        _scatter(N, g, weights[t], F, 9)


@jit
def element(q, shape, ref, weights, abd, offset, pressure, F, K):
    """Write one order-zero force and optional tangent on normalized inputs."""
    F[:] = 0.0
    if K is not None:
        K[:] = 0.0
    if pressure[1] == 0.0 and not np.any(ref[:, 4]):
        _axis(q, shape, ref, weights, abd, offset, pressure[0], F, K)
    else:
        _full(q, shape, ref, weights, abd, offset, pressure, F, K)


@jit
def polynomial(q, shape, ref, weights, abd, offset, pressure, F, W):
    """Write force and five real coefficients before imposing the joint map.

    At order n the angular derivatives contribute i*n and -n².
    Combine transpose blocks after integration. Odd powers multiply i.
    """
    F[:] = 0.0
    W[:] = 0.0
    N = np.empty((9, 12))
    scratch = np.empty_like(N)
    x = np.zeros(18)
    g = np.empty(18)
    H = np.empty((18, 18))
    cross = np.zeros((12, 12))
    for t in range(len(weights)):
        _interpolate(q, shape[t], x, N, 0)
        energy.hessian(x, ref[t], abd, offset, pressure, g, H)
        w = weights[t]
        _scatter(N, g, w, F, 9)
        _project(N, H, 0, 9, 0, 9, w, scratch, W[0])
        _project(N, H, 0, 9, 9, 6, w, scratch, W[1])
        _project(N, H, 9, 6, 9, 6, w, scratch, W[2])
        _project(N, H, 0, 9, 15, 3, w, scratch, cross)
        _project(N, H, 9, 6, 15, 3, w, scratch, W[3])
        _project(N, H, 15, 3, 15, 3, w, scratch, W[4])
    for i in range(12):
        for j in range(12):
            W[2, i, j] -= cross[i, j] + cross[j, i]
        for power in (1, 3):
            W[power, i, i] = 0.0
            for j in range(i):
                W[power, i, j] -= W[power, j, i]
                W[power, j, i] = -W[power, i, j]


@jit
def _evaluate(q, shape, ref, weights, abd, offset, pressure, forces, matrices, modes):
    for e in range(len(q)):
        if modes is not None:
            polynomial(
                q[e],
                shape[e],
                ref[e],
                weights[e],
                abd[e],
                offset[e],
                pressure[e],
                forces[e],
                modes[e],
            )
        else:
            K = None if matrices is None else matrices[e]
            element(
                q[e], shape[e], ref[e], weights[e], abd[e], offset[e], pressure[e], forces[e], K
            )


def derivatives(q, shape, reference, weights, abd, offset, pressure):
    """Return every 12-vector and consistent tangent."""
    ref, p = energy.normalize(reference, pressure)
    F = np.empty((len(q), 12))
    K = np.empty((len(q), 12, 12))
    _evaluate(q, shape, ref, weights, abd, offset, p, F, K, None)
    return F, K


def residual(q, shape, reference, weights, abd, offset, pressure):
    """Skip tangent assembly for rejected trial steps."""
    ref, p = energy.normalize(reference, pressure)
    F = np.empty((len(q), 12))
    _evaluate(q, shape, ref, weights, abd, offset, p, F, None, None)
    return F


def modal_coefficients(q, shape, reference, weights, abd, offset, pressure):
    """Return H0 through H4. Odd powers carry a factor of i."""
    ref, p = energy.normalize(reference, pressure)
    W = np.empty((len(q), 5, 12, 12))
    _evaluate(q, shape, ref, weights, abd, offset, p, np.empty((len(q), 12)), None, W)
    return W


def _batch(function, q, shape, reference, weights, abd, thermal, pressure):
    return [
        function(q[i], shape, reference, weights, abd[i], thermal[i], pressure[i])
        for i in range(len(q))
    ]


def batch_derivatives(q, shape, reference, weights, abd, thermal, pressure):
    pairs = _batch(derivatives, q, shape, reference, weights, abd, thermal, pressure)
    return tuple(np.stack(blocks) for blocks in zip(*pairs, strict=True))


def batch_residual(q, shape, reference, weights, abd, thermal, pressure):
    return np.stack(_batch(residual, q, shape, reference, weights, abd, thermal, pressure))


def batch_modal(q, shape, reference, weights, abd, thermal, pressure):
    return np.stack(
        _batch(modal_coefficients, q, shape, reference, weights, abd, thermal, pressure)
    )
