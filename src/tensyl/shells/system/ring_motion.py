"""Motion and virtual work at one end of a shell on an attachment ring.

See the rotating frame in the branched-shell guide. The Fourier model
needs the end motion. The drawing also needs its angular derivative.
A leading d in these kernels denotes that derivative. No dot product
takes a complex conjugate, so a step in any coordinate is admissible.
"""

import numpy as np

from tensyl.core.compiled import jit

_STEP = 1e-30


@jit
def _dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


@jit
def _frame(z, dz, radius):
    t = np.array([z[10], z[11] - z[2], radius + z[1] + z[12]])
    dt = np.array([dz[10], dz[11] - dz[2], dz[1] + dz[12]])
    length = np.sqrt(_dot(t, t))
    h = t / length
    dl = _dot(h, dt)
    dh = (dt - h * dl) / length
    # Shortest rotation from the undeformed hoop to h. Its first
    # two columns are e_i - h_i k and its last column is h.
    k = h.copy()
    k[2] += 1
    k /= 1 + h[2]
    dk = (dh - k * dh[2]) / (1 + h[2])
    return h, dh, k, dk, length, dl


@jit
def _branch(z, dz, info):
    _, offset, tx, tr = info
    c, s = np.cos(z[3]), np.sin(z[3])
    a = np.array([c * z[4] - s * (offset + z[5]), s * z[4] + c * (offset + z[5]), z[6]])
    da = np.array(
        [c * dz[4] - s * dz[5] - dz[3] * a[1], s * dz[4] + c * dz[5] + dz[3] * a[0], dz[6]]
    )
    c1, s1 = np.cos(z[3] + z[7]), np.sin(z[3] + z[7])
    x, r = c1 * tx - s1 * tr, s1 * tx + c1 * tr
    b = np.array([(1 + z[8]) * x, (1 + z[8]) * r, z[9]])
    dw = dz[3] + dz[7]
    db = np.array([dz[8] * x - dw * b[1], dz[8] * r + dw * b[0], dz[9]])
    return a, da, b, db, c, s, x, r


@jit
def _rotate(frame, v, dv):
    h, dh, k, dk, _, _ = frame
    p = h[0] * v[0] + h[1] * v[1]
    dp = dh[0] * v[0] + dh[1] * v[1] + h[0] * dv[0] + h[1] * dv[1]
    a = v[2] * h - p * k
    da = dv[2] * h + v[2] * dh - dp * k - p * dk
    for i in range(2):
        a[i] += v[i]
        da[i] += dv[i]
    return a, da


@jit
def _end(pos, slope, tx, tr):
    return np.array(
        [
            pos[0],
            tx * slope[0] + tr * slope[1],
            pos[1],
            tx * slope[1] - tr * slope[0],
            pos[2],
            slope[2],
        ]
    )


@jit
def trace(z, dz, info):
    """The physical trace and its derivative in direction dz."""
    radius, offset, tx, tr = info
    frame = _frame(z, dz, radius)
    a, da, b, db, _, _, _, _ = _branch(z, dz, info)
    pos, dpos = _rotate(frame, a, da)
    slope, dslope = _rotate(frame, b, db)
    pos[1] -= offset
    slope[0] -= tx
    slope[1] -= tr
    return _end(z[:3] + pos, slope, tx, tr), _end(dz[:3] + dpos, dslope, tx, tr)


@jit
def _reverse(frame, v, dv, y, dy):
    """Pull y through the shortest rotation with respect to v and h."""
    h, dh, k, dk, _, _ = frame
    t = _dot(k, y)
    dt = _dot(dk, y) + _dot(k, dy)
    p = (h[0] * v[0] + h[1] * v[1]) / (1 + h[2])
    dp = (dh[0] * v[0] + dh[1] * v[1] + h[0] * dv[0] + h[1] * dv[1] - p * dh[2]) / (1 + h[2])
    f = y - t * h
    df = dy - dt * h - t * dh
    f[2] = _dot(h, y)
    df[2] = _dot(dh, y) + _dot(h, dy)
    w = (v[2] - p) * y
    dw = (dv[2] - dp) * y + (v[2] - p) * dy
    for i in range(2):
        w[i] -= t * v[i]
        dw[i] -= dt * v[i] + t * dv[i]
    w[2] += p * t
    dw[2] += dp * t + p * dt
    return f, df, w, dw


@jit
def _forces(action, tx, tr):
    return (
        np.array([action[0], action[2], action[4]]),
        np.array([tx * action[1] - tr * action[3], tr * action[1] + tx * action[3], action[5]]),
    )


@jit
def _spin(a, b):
    return a[0] * b[1] - a[1] * b[0]


@jit
def _hoop(frame, w, dw):
    h, dh, _, _, length, dl = frame
    p = _dot(h, w)
    dp = _dot(h, dw) + _dot(dh, w)
    g = (w - h * p) / length
    dg = (dw - dh * p - h * dp - g * dl) / length
    return g, dg


@jit
def trace_pullback(z, dz, info, force, moment):
    """Gradient of force.f + moment.Df dz with respect to z and dz.

    The derivative of Df.T moment gives the Hessian action. Giving
    moment the rate force adds Df.T force in the very same pass.
    """
    radius, _, tx, tr = info
    frame = _frame(z, dz, radius)
    a, da, b, db, c, s, x, r = _branch(z, dz, info)
    y, slope = _forces(moment, tx, tr)
    dy, dslope = _forces(force, tx, tr)
    f, df, u, du = _reverse(frame, a, da, y, dy)
    j, dj, v, dv = _reverse(frame, b, db, slope, dslope)
    g, dg = _hoop(frame, u + v, du + dv)
    out = np.empty_like(z)
    dout = np.empty_like(z)
    out[:3], dout[:3] = y, dy
    out[1] += g[2]
    out[2] -= g[1]
    dout[1] += dg[2]
    dout[2] -= dg[1]
    out[7] = _spin(b, j)
    dout[7] = _spin(db, j) + _spin(b, dj)
    out[3] = _spin(a, f) + out[7]
    dout[3] = _spin(da, f) + _spin(a, df) + dout[7]
    out[4], out[5], out[6] = c * f[0] + s * f[1], c * f[1] - s * f[0], f[2]
    dout[4] = c * df[0] + s * df[1] + dz[3] * out[5]
    dout[5] = c * df[1] - s * df[0] - dz[3] * out[4]
    dout[6] = df[2]
    out[8], out[9] = x * j[0] + r * j[1], j[2]
    dout[8] = x * dj[0] + r * dj[1] + (dz[3] + dz[7]) * (x * j[1] - r * j[0])
    dout[9] = dj[2]
    out[10:], dout[10:] = g, dg
    return dout, out


@jit
def endpoint_motion(z, info, out):
    out[:] = trace(z, np.zeros_like(z), info)[0]
    return out


@jit
def pullback(z, info, action, out):
    out[:] = trace_pullback(z, np.zeros_like(z), info, action, np.zeros_like(action))[0]
    return out


@jit
def _maps(z, info):
    f = np.empty((len(z), 6))
    J = np.empty((len(z), 6, 13))
    buf = np.empty(6, np.complex128)
    for i in range(len(z)):
        endpoint_motion(z[i], info[i], f[i])
        x = z[i].astype(np.complex128)
        for j in range(13):
            x[j] += 1j * _STEP
            endpoint_motion(x, info[i], buf)
            J[i, :, j] = buf.imag / _STEP
            x[j] = z[i, j]
    return f, J


@jit
def _second(z, info, action):
    H = np.empty((len(z), 13, 13))
    buf = np.empty(13, np.complex128)
    for i in range(len(z)):
        x = z[i].astype(np.complex128)
        for j in range(13):
            x[j] += 1j * _STEP
            pullback(x, info[i], action[i], buf)
            H[i, :, j] = buf.imag / _STEP
            x[j] = z[i, j]
    return H


def _arguments(z, info):
    z = np.asarray(z, float)
    if z.shape[-1:] != (13,):
        raise ValueError("A ring trace needs thirteen coordinates.")
    shape = z.shape[:-1]
    return shape, z.reshape(-1, 13), np.broadcast_to(info, (*shape, 4)).reshape(-1, 4)


def maps(z, info):
    """Endpoint values and Jacobian for every ring and angle."""
    shape, z, info = _arguments(z, info)
    f, J = _maps(z, info)
    return f.reshape(*shape, 6), J.reshape(*shape, 6, 13)


def second(z, info, action):
    """Hessian of the work of a fixed end force and moment."""
    shape, z, info = _arguments(z, info)
    action = np.broadcast_to(action, (*shape, 6)).reshape(-1, 6)
    return _second(z, info, action).reshape(*shape, 13, 13)
