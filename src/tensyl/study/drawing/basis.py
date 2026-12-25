"""Tensor products of exact meridian and trigonometric Hermite interpolation."""

from __future__ import annotations

import numpy as np

from tensyl.geometry.meridian import _sweep_angle
from tensyl.shells.element.mesh import hermite_basis


def cardinal(x, h):
    if not np.ndim(h):
        return hermite_basis(x, h)
    return tuple(y[:, 0] for y in hermite_basis(x[:, None], h[:, None]))


def hoop(a, b, t):
    h = b - a
    y, d, dd = cardinal((t - a) / h, h)
    scale = np.stack((np.ones_like(h), h, np.ones_like(h), h), axis=-1)
    return y * scale, d * scale / h[..., None], dd * scale / h[..., None] ** 2


def frame(t):
    z = np.zeros_like(t)
    c, s = np.cos(t), np.sin(t)
    return np.stack(
        [np.stack([z + 1, z, z], -1), np.stack([z, c, s], -1), np.stack([z, -s, c], -1)], -2
    )


def shape(m, n, ids, u, t):
    """Map Cartesian values and slopes to the six cylindrical shell derivatives."""
    p = m.profiles[n]
    i, j = np.asarray([m.cells[k][1:3] for k in ids]).T
    a, b = m.bounds[n][i], m.bounds[n][i + 1]
    h = b - a
    v = p(u)
    y, d, dd = cardinal((u - a) / h, _sweep_angle(p.surface) * h)
    scale = np.column_stack((np.ones_like(h), p(a).speed * h, np.ones_like(h), p(b).speed * h))
    velocity = h * v.speed
    log = h * (v.x_u * v.x_uu + v.radius_u * v.radius_uu) / v.speed**2
    meridian = [
        y * scale,
        d * scale / velocity[:, None],
        (dd - d * log[:, None]) * scale / velocity[:, None] ** 2,
    ]
    angular = hoop(m.theta[j], m.theta[j + 1], t)
    r = frame(t)
    spin = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]])
    dr = spin @ r
    ddr = spin @ dr

    def product(i, j):
        return np.einsum(
            "pij,pkl->pikjl", meridian[i].reshape(-1, 2, 2), angular[j].reshape(-1, 2, 2)
        ).reshape(-1, 16)

    def block(i, j):
        s = product(i, j)[:, None, :, None] * r[:, :, None, :]
        if j:
            s += j * product(i, j - 1)[:, None, :, None] * dr[:, :, None, :]
        if j == 2:
            s += product(i, 0)[:, None, :, None] * ddr[:, :, None, :]
        return s

    return np.stack(
        [block(0, 0), block(1, 0), block(2, 0), block(0, 1), block(1, 1), block(0, 2)], axis=1
    ).reshape(-1, 18, 48)


def interpolation(m):
    result = np.empty((len(m.u), 18, 48))
    for name in m.profiles:
        indices = np.flatnonzero(m.owners == name)
        for part in np.array_split(indices, max(1, len(indices) // 2048)):
            result[part] = shape(m, name, m.cell[part], m.u[part], m.angle[part])
    return result
