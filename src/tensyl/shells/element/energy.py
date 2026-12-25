"""Force and stiffness per undeformed area at one shell quadrature point.

Differentiate the potential in docs/theory/shell-energy.md. The first and
second fundamental forms follow Ciarlet and Mardare, pp. 44–46. The pressure
face follows the moving normal (Dumas, 2009, Theorem 1). Positive internal
pressure contributes minus the pressure times the change of volume.

Use a symmetric ABD and give the field and outputs the same dtype. For
a complex step in a load or section parameter, cast the field to complex
as well. None of the dot products below take a complex conjugate.
"""

from __future__ import annotations

import numpy as np

from tensyl.core.compiled import jit


def normalize(reference, pressure) -> tuple[np.ndarray, np.ndarray]:
    """Give each point (r, tx, tr, k, z, x) and each load (value, gradient).

    The mesh appends z only for an offset skin and x only for a pressure
    gradient. At a single point or on one element, pressure is a scalar
    or a pair. For an array of elements it has one more leading axis.
    """
    ref, p = np.asarray(reference), np.asarray(pressure)
    graded = p.ndim == (2 if ref.ndim == 3 else 1)
    if not graded:
        p = np.stack((p, np.zeros_like(p)), axis=-1)
    if ref.shape[-1] == 6:
        return np.ascontiguousarray(ref), np.ascontiguousarray(p)
    out = np.zeros((*ref.shape[:-1], 6), dtype=ref.dtype)
    out[..., :4] = ref[..., :4]
    if ref.shape[-1] == 5:
        out[..., 5 if graded else 4] = ref[..., 4]
    return out, np.ascontiguousarray(p)


@jit(inline="always")
def _workspace(x):
    # Keep the same buffers from one meridian station to the next.
    return (
        np.empty((5, 3), dtype=x.dtype),
        np.empty(3, dtype=x.dtype),
        np.empty(3, dtype=x.dtype),
        np.empty((3, 3), dtype=x.dtype),
        np.empty(6, dtype=x.dtype),
    )


@jit(inline="always")
def _derivatives(x, ri, y):
    # The local hoop runs against positive theta. Differentiating the
    # rotating basis adds (0, -u_theta, u_r) to each angular derivative.
    for i in range(3):
        y[0, i] = x[3 + i]
        y[2, i] = x[6 + i]
    y[1, 0] = -ri * x[9]
    y[1, 1] = -ri * (x[10] - x[2])
    y[1, 2] = -ri * (x[11] + x[1])
    y[3, 0] = ri * ri * x[15]
    y[3, 1] = ri * ri * (x[16] - 2 * x[11] - x[1])
    y[3, 2] = ri * ri * (x[17] + 2 * x[10] - x[2])
    y[4, 0] = -ri * x[12]
    y[4, 1] = -ri * (x[13] - x[5])
    y[4, 2] = -ri * (x[14] + x[4])


@jit(inline="always")
def _pull(f, ri, out):
    """Transpose of x -> (ds, dh, dss, dhh, dsh, u). Only pressure acts on u directly."""
    rr = ri * ri
    out[0] = f[15]
    out[1] = f[16] - ri * f[5] - rr * f[10]
    out[2] = f[17] + ri * f[4] - rr * f[11]
    out[3] = f[0]
    out[4] = f[1] - ri * f[14]
    out[5] = f[2] + ri * f[13]
    out[9] = -ri * f[3]
    out[10] = -ri * f[4] + 2 * rr * f[11]
    out[11] = -ri * f[5] - 2 * rr * f[10]
    for i in range(3):
        out[6 + i] = f[6 + i]
        out[12 + i] = -ri * f[12 + i]
        out[15 + i] = rr * f[9 + i]


@jit(inline="always")
def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


@jit(inline="always")
def _kinematics(x, tx, tr, k, ri, work):
    y, dn, n, m, e = work
    _derivatives(x, ri, y)
    ds, dh, dss, dhh, dsh = y
    A = tx + ds[0], tr + ds[1], ds[2]
    B = dh[0], dh[1], dh[2] - 1
    N = -tr, tx, 0.0
    # Form the change in the area vector directly. Subtracting two nearly
    # equal normals would leave a false bending moment on an unloaded shell.
    delta = (
        -ds[1] + A[1] * dh[2] - A[2] * dh[1],
        ds[0] + A[2] * dh[0] - A[0] * dh[2],
        A[0] * dh[1] - A[1] * dh[0],
    )
    change = 2 * _dot(N, delta) + _dot(delta, delta)
    norm = np.sqrt(1 + change)
    j = change / (1 + norm)
    for i in range(3):
        dn[i] = (delta[i] - N[i] * j) / norm
        n[i] = N[i] + dn[i]
        # Each curvature strain has the form n dot m plus a constant.
        m[0, i] = -k * N[i] - dss[i]
        m[1, i] = -dhh[i]
        m[2, i] = -2 * dsh[i]
    m[1, 1] += ri
    m[2, 2] += 2 * tr * ri
    e[0] = tx * ds[0] + tr * ds[1] + 0.5 * _dot(ds, ds)
    e[1] = -dh[2] + 0.5 * _dot(dh, dh)
    e[2] = tx * dh[0] + tr * dh[1] + _dot(ds, B)
    e[3] = 0.5 * k * _dot(dn, dn) - _dot(n, dss)
    e[4] = ri * dn[1] - _dot(n, dhh)
    e[5] = 2 * (tr * ri * dn[2] - _dot(n, dsh))
    return A, B, tx + delta[1], delta[2], n, norm, m, e


@jit(inline="always")
def _jacobian(A, B, n, norm, m):
    # Rows of G are the derivatives of A cross B in the six tangent
    # coordinates. Project out the normal to differentiate the unit normal.
    G = np.zeros((6, 3), dtype=n.dtype)
    G[0, 1], G[0, 2] = -B[2], B[1]
    G[1, 0], G[1, 2] = B[2], -B[0]
    G[2, 0], G[2, 1] = -B[1], B[0]
    G[3, 1], G[3, 2] = A[2], -A[1]
    G[4, 0], G[4, 2] = -A[2], A[0]
    G[5, 0], G[5, 1] = A[1], -A[0]
    D = np.empty((6, 3), dtype=n.dtype)
    # The first six rows are the strain derivatives. An offset pressure
    # face also needs the area stretch, axial normal and axial displacement.
    J = np.zeros((9, 18), dtype=n.dtype)
    for i in range(6):
        J[6, i] = _dot(n, G[i])
        for c in range(3):
            D[i, c] = (G[i, c] - n[c] * J[6, i]) / norm
        J[7, i] = D[i, 0]
        for a in range(3):
            J[3 + a, i] = _dot(m[a], D[i])
    J[8, 15] = 1
    for i in range(3):
        J[0, i], J[1, 3 + i] = A[i], B[i]
        J[2, i], J[2, 3 + i] = B[i], A[i]
        J[3, 6 + i], J[4, 9 + i], J[5, 12 + i] = -n[i], -n[i], -2 * n[i]
    return G, D, J


@jit(inline="always")
def _pair(K, i, j, value):
    K[i, j] += value
    K[j, i] += value


@jit(inline="always")
def _layer(e, ref, norm, nx, p, slope, S, C):
    """Add the work between the datum and the face at signed distance z.

    At height h the area per unit reference area is norm + (h U + h² V) / norm.
    Integrate against -(p + slope h n_x). Only the current volume and
    first moment enter the derivatives, since the reference is fixed.
    """
    r, tx, _, k, z, _ = ref
    a, b, c, d, e2, f = e
    h1, h2 = d - k, e2 + tx / r
    U = (1 + 2 * b) * h1 + (1 + 2 * a) * h2 - c * f
    V = h1 * h2 - 0.25 * f * f
    dU = np.array([2 * h2, 2 * h1, -f, 1 + 2 * b, 1 + 2 * a, -c])
    dV = np.array([0.0, 0.0, 0.0, h2, h1, -0.5 * f])
    z2, z3, z4 = z * z / 2, z**3 / 3, z**4 / 4
    # Coefficients of norm, U and V in the integrated potential.
    alpha = -(p * z + slope * nx * z2)
    beta = -(p * z2 + slope * nx * z3) / norm
    gamma = -(p * z3 + slope * nx * z4) / norm
    curved = beta * U + gamma * V
    S[6] = alpha - curved / norm
    S[7] = -slope * (z2 * norm + (z3 * U + z4 * V) / norm)
    S[8] = -slope * (z * norm + (z2 * U + z3 * V) / norm)
    for i in range(6):
        force = beta * dU[i] + gamma * dV[i]
        S[i] += force
        if C is not None:
            _pair(C, i, 6, -force / norm)
            _pair(C, i, 7, -slope * (z3 * dU[i] + z4 * dV[i]) / norm)
            _pair(C, i, 8, -slope * (z2 * dU[i] + z3 * dV[i]) / norm)
    if C is not None:
        _pair(C, 0, 4, 2 * beta)
        _pair(C, 1, 3, 2 * beta)
        _pair(C, 2, 5, -beta)
        _pair(C, 3, 4, gamma)
        C[5, 5] -= 0.5 * gamma
        C[6, 6] = 2 * curved / (norm * norm)
        _pair(C, 6, 7, -slope * (z2 - (z3 * U + z4 * V) / (norm * norm)))
        _pair(C, 6, 8, -slope * (z - (z2 * U + z3 * V) / (norm * norm)))


@jit(inline="always")
def _material(J, C, count):
    """Jᵀ C J. Most strain rows involve only one second derivative."""
    CJ = np.zeros_like(J)
    K = np.zeros((18, 18), dtype=J.dtype)
    for i in range(count):
        for a in range(count):
            c = C[i, a]
            if c != 0:
                for j in range(18):
                    CJ[i, j] += c * J[a, j]
    for a in range(count):
        for i in range(18):
            v = J[a, i]
            if v != 0:
                for j in range(18):
                    K[i, j] += v * CJ[a, j]
    return K


@jit(inline="always")
def _geometric(K, J, S, D, n, norm, m, p, wr, wt):
    for i in range(3):
        K[i, i] += S[0]
        K[3 + i, 3 + i] += S[1]
        _pair(K, i, 3 + i, S[2])
    # Contract the second variation of n with M before forming the
    # stiffness. A pressure gradient adds a moment about the datum.
    M = np.empty(3, dtype=n.dtype)
    for i in range(3):
        M[i] = S[3] * m[0, i] + S[4] * m[1, i] + S[5] * m[2, i]
    M[0] += S[7]
    normal = _dot(n, M)
    projected = np.empty(6, dtype=n.dtype)
    for i in range(6):
        projected[i] = _dot(D[i], M) / norm
        for c in range(3):
            _pair(K, i, 6 + c, -S[3] * D[i, c])
            _pair(K, i, 9 + c, -S[4] * D[i, c])
            _pair(K, i, 12 + c, -2 * S[5] * D[i, c])
    for i in range(6):
        for j in range(6):
            K[i, j] += (S[6] * norm - normal) * _dot(D[i], D[j])
            K[i, j] -= J[6, i] * projected[j] + J[6, j] * projected[i]
    # Only mixed tangent derivatives survive in the second variation of A cross B.
    for i in range(3):
        M[i] = (M[i] - normal * n[i]) / norm + S[6] * n[i]
    M[1] -= p * wr
    M[2] -= p * wt
    _pair(K, 0, 4, M[2])
    _pair(K, 0, 5, -M[1])
    _pair(K, 1, 3, -M[2])
    _pair(K, 1, 5, M[0])
    _pair(K, 2, 3, M[1])
    _pair(K, 2, 4, -M[0])


@jit(inline="always")
def _point(x, ref, abd, offset, pressure, g, H):
    r, tx, tr, k, z, station = ref
    ri = 1 / r
    slope = pressure[1]
    p = pressure[0] + slope * (station + x[0])
    A, B, ar, at, n, norm, m, e = _kinematics(x, tx, tr, k, ri, _workspace(x))
    G, D, J = _jacobian(A, B, n, norm, m)
    S = np.zeros(9, dtype=x.dtype)
    C = None if H is None else np.zeros((9, 9), dtype=x.dtype)
    for i in range(6):
        S[i] = -offset[i]
        for j in range(6):
            S[i] += abd[i, j] * e[j]
            if C is not None:
                C[i, j] = abd[i, j]
    count = 6
    if z != 0:
        _layer(e, ref, norm, n[0], p, slope, S, C)
        count = 9
    f = np.zeros(18, dtype=x.dtype)
    for a in range(count):
        for i in range(18):
            f[i] += S[a] * J[a, i]

    # The flux through the datum is w dot (A cross B). Its pressure
    # varies with axial position, including the axial displacement.
    wr, wt = 0.5 * (r + x[1]), 0.5 * x[2]
    for i in range(6):
        f[i] -= p * (wr * G[i, 1] + wt * G[i, 2])
    f[15] -= slope * (wr * ar + wt * at)
    f[16] -= 0.5 * p * ar
    f[17] -= 0.5 * p * at
    _pull(f, ri, g)
    if H is not None:
        K = _material(J, C, count)
        _geometric(K, J, S, D, n, norm, m, p, wr, wt)
        for i in range(6):
            _pair(K, i, 15, -slope * (wr * G[i, 1] + wt * G[i, 2]))
            _pair(K, i, 16, -0.5 * p * G[i, 1])
            _pair(K, i, 17, -0.5 * p * G[i, 2])
        _pair(K, 15, 16, -0.5 * slope * ar)
        _pair(K, 15, 17, -0.5 * slope * at)
        right = np.empty_like(K)
        for i in range(18):
            _pull(K[i], ri, right[i])
        for j in range(18):
            _pull(right[:, j], ri, H[:, j])


@jit
def gradient(x, ref, abd, offset, pressure, g):
    """Write the 18 force entries without evaluating a tangent."""
    _point(x, ref, abd, offset, pressure, g, None)


@jit
def hessian(x, ref, abd, offset, pressure, g, H):
    """Write force and tangent in field order (value, s, ss, theta, s-theta, theta-theta)."""
    _point(x, ref, abd, offset, pressure, g, H)
