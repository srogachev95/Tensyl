"""Carry the ring motion and its angular derivative to a Cartesian shell node.

The ring trace uses cylindrical components. The drawing interpolates
Cartesian components, so an angular derivative crosses a rotating frame
twice. Pull the nodal loads back through the same two changes of frame
to keep the work of a force or moment unchanged.
"""

import numpy as np

from tensyl.core.compiled import jit
from tensyl.shells.system.ring_motion import trace, trace_pullback

_STEP = 1e-30


@jit
def _rotate(v, c, s):
    return np.array([v[0], c * v[1] + s * v[2], c * v[2] - s * v[1]])


@jit
def _spin(v):
    # For the Cartesian-to-cylindrical rotation R, R' = S R and S.T = -S.
    return np.array([0.0, v[2], -v[1]])


@jit
def _inputs(z, c, s):
    """Resolve displacement and its first two angular derivatives on the ring."""
    a = _rotate(z[:3], c, s)
    b = _rotate(z[3:6], c, s)
    d = _rotate(z[6:9], c, s)
    da = b + _spin(a)
    dda = d + 2 * _spin(b) + _spin(_spin(a))
    y = np.concatenate((a, z[9:10], z[15:19], z[11:13], da))
    dy = np.concatenate((da, z[10:11], z[19:23], z[13:15], dda))
    return y, dy


@jit
def _inputs_transpose(g, dg, c, s):
    # Both y and dy contain da. Collect its work before undoing the rotation.
    da = g[10:] + dg[:3]
    dda = dg[10:]
    a = g[:3] - _spin(da) + _spin(_spin(dda))
    b = da - 2 * _spin(dda)
    out = np.empty(23, dtype=g.dtype)
    out[:3] = _rotate(a, c, -s)
    out[3:6] = _rotate(b, c, -s)
    out[6:9] = _rotate(dda, c, -s)
    out[9], out[10] = g[3], dg[3]
    out[11:13], out[13:15] = g[8:10], dg[8:10]
    out[15:19], out[19:23] = g[4:8], dg[4:8]
    return out


@jit
def _outputs(f, df, tx, tr, c, s):
    """Cartesian displacement, meridian slope and their angular derivatives."""
    out = np.empty(12, dtype=f.dtype)
    for i in (0, 1):
        v = f[i::2].copy()
        d = df[i::2].copy()
        if i == 1:
            v[0], v[1] = tx * v[0] - tr * v[1], tr * v[0] + tx * v[1]
            d[0], d[1] = tx * d[0] - tr * d[1], tr * d[0] + tx * d[1]
        start = 6 * i
        out[start : start + 3] = _rotate(v, c, -s)
        out[start + 3 : start + 6] = _rotate(d - _spin(v), c, -s)
    return out


@jit
def _outputs_transpose(action, tx, tr, c, s):
    force, moment = np.empty(6), np.empty(6)
    for i in (0, 1):
        start = 6 * i
        d = _rotate(action[start + 3 : start + 6], c, s)
        v = _rotate(action[start : start + 3], c, s) + _spin(d)
        if i == 1:
            v[0], v[1] = tx * v[0] + tr * v[1], tx * v[1] - tr * v[0]
            d[0], d[1] = tx * d[0] + tr * d[1], tx * d[1] - tr * d[0]
        force[i::2], moment[i::2] = v, d
    return force, moment


@jit
def _node(z, info, c, s):
    y, dy = _inputs(z, c, s)
    f, df = trace(y, dy, info[:4])
    return _outputs(f, df, info[2], info[3], c, s)


@jit
def node_maps(z, info):
    """Motion and Jacobian at each shell node attached to a ring."""
    f = np.empty((len(z), 12))
    J = np.empty((len(z), 12, 23))
    for i in range(len(z)):
        c, s = np.cos(info[i, 4]), np.sin(info[i, 4])
        f[i] = _node(z[i], info[i], c, s)
        x = z[i].astype(np.complex128)
        for j in range(23):
            x[j] += 1j * _STEP
            J[i, :, j] = _node(x, info[i], c, s).imag / _STEP
            x[j] = z[i, j]
    return f, J


@jit
def node_second(z, info, action):
    """Hessian of the work of the nodal actions, one block per attachment."""
    H = np.empty((len(z), 23, 23))
    for i in range(len(z)):
        c, s = np.cos(info[i, 4]), np.sin(info[i, 4])
        force, moment = _outputs_transpose(action[i], info[i, 2], info[i, 3], c, s)
        x = z[i].astype(np.complex128)
        for j in range(23):
            x[j] += 1j * _STEP
            y, dy = _inputs(x, c, s)
            g, dg = trace_pullback(y, dy, info[i, :4], force, moment)
            H[i, :, j] = _inputs_transpose(g, dg, c, s).imag / _STEP
            x[j] = z[i, j]
    return H
