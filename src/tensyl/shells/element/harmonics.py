"""Real sine and cosine trial functions and projection of shell energy."""

from __future__ import annotations

import numpy as np
from numba import prange

from tensyl.core.compiled import jit, parallel
from tensyl.shells.element import energy
from tensyl.shells.element.kinematics import measures


def complex_columns(a):
    """Pack real columns for modal output, keeping a lone last polynomial real."""
    if a.shape[-1] % 2 == 0:
        a = np.pad(a, [(0, 0)] * (a.ndim - 1) + [(0, 1)])
    return np.concatenate((a[..., :1], a[..., 1::2] - 1j * a[..., 2::2]), axis=-1)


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


# The 18 physical field entries divide into 9 values and meridional
# derivatives, 6 first angular derivatives and 3 second angular derivatives.
_START = (0, 9, 15, 18)
_FORCE, _TANGENT, _ACTION, _BLOCKS = range(4)


@jit(inline="always")
def _angular(q, phi, dofs):
    """Evaluate each of the 12 nodal coordinates and its two angular derivatives."""
    for a in range(3):
        for i in range(12):
            x = 0.0
            for k in range(q.shape[1]):
                x += phi[a, k] * q[i, k]
            dofs[a, i] = x


@jit(inline="always")
def _field(dofs, shape, x):
    for a in range(3):
        for i in range(_START[a], _START[a + 1]):
            value = 0.0
            for j in range(12):
                value += shape[i - _START[a], j] * dofs[a, j]
            x[i] = value


@jit(inline="always")
def _apply(H, direction, g):
    # Act on the 18 physical entries before projecting back to the waves.
    for i in range(18):
        v = 0.0
        for j in range(18):
            v += H[i, j] * direction[j]
        g[i] = v


@jit(inline="always")
def _force_block(g, shape, weight, force):
    for a in range(3):
        for i in range(_START[a], _START[a + 1]):
            factor = weight * g[i]
            for j in range(12):
                force[a, j] += factor * shape[i - _START[a], j]


@jit(inline="always")
def _stiffness_block(H, shape, weight, block):
    """Accumulate the lower triangle of the three by three array of 12×12 blocks."""
    right = np.empty((18, 12))
    for b in range(3):
        for i in range(_START[b], 18):
            for k in range(12):
                right[i, k] = 0.0
            for j in range(_START[b], _START[b + 1]):
                factor = weight * H[i, j]
                for k in range(12):
                    right[i, k] += factor * shape[j - _START[b], k]
        for a in range(b, 3):
            for i in range(_START[a], _START[a + 1]):
                for j in range(12):
                    value = shape[i - _START[a], j]
                    if value != 0:
                        for k in range(12):
                            block[12 * a + j, 12 * b + k] += value * right[i, k]


@jit(inline="always")
def _complete(block):
    for i in range(len(block)):
        for j in range(i):
            block[j, i] = block[i, j]


@jit(inline="always")
def _project_force(force, phi, f):
    for a in range(3):
        for i in range(12):
            for k in range(phi.shape[1]):
                f[i, k] += force[a, i] * phi[a, k]


@jit(inline="always")
def _column(block, phi, i, j, k):
    return phi[0, k] * block[i, j] + phi[1, k] * block[12 + i, j] + phi[2, k] * block[24 + i, j]


@jit
def _project_stiffness(block, phi, K):
    """Sum over the three derivative orders before forming each pair of waves."""
    width = phi.shape[1]
    for i in range(12):
        for j in range(i + 1):
            for k in range(width):
                a = _column(block, phi, i, j, k)
                b = _column(block, phi, i, 12 + j, k)
                c = _column(block, phi, i, 24 + j, k)
                for m in range(width):
                    K[i * width + k, j * width + m] += a * phi[0, m] + b * phi[1, m] + c * phi[2, m]


@jit
def _element(q, v, shape, ref, weights, abd, offset, pressure, phi, variable, op, f, K, cache):
    dofs = np.empty((3, 12))
    direction = np.empty_like(dofs)
    force = np.empty_like(dofs)
    x = np.empty(18)
    dx = np.empty(18)
    g = np.empty(18)
    H = np.empty((18, 18))
    block = np.empty((36, 36))
    angles = phi.shape[1]
    stiffness = op in (_TANGENT, _BLOCKS)
    # At fixed angles integrate the whole meridian before projecting. On
    # a taper each station can have its own angular rule and needs its own row.
    rows = angles * len(shape) if variable else angles
    for row in range(rows):
        start = row // angles
        stop = start + 1 if variable else len(shape)
        t = row % angles
        basis = phi[start, t]
        _angular(q, basis, dofs)
        if op == _ACTION:
            _angular(v, basis, direction)
        force.fill(0.0)
        if stiffness:
            block.fill(0.0)
        for s in range(start, stop):
            _field(dofs, shape[s], x)
            if op == _FORCE:
                energy.gradient(x, ref[s], abd, offset[s, t], pressure, g)
            else:
                energy.hessian(x, ref[s], abd, offset[s, t], pressure, g, H)
            if op == _ACTION:
                _field(direction, shape[s], dx)
                _apply(H, dx, g)
            if op != _BLOCKS:
                _force_block(g, shape[s], weights[s, t], force)
            if stiffness:
                _stiffness_block(H, shape[s], weights[s, t], block)
        if op != _BLOCKS:
            _project_force(force, basis, f)
        if stiffness:
            _complete(block)
            if op == _BLOCKS:
                cache[row] = block
            else:
                _project_stiffness(block, basis, K)
    if op == _TANGENT:
        _complete(K)


@parallel
def _assemble(q, v, shape, ref, weights, abd, offset, pressure, phi, variable, op, f, K, cache):
    for e in prange(len(q)):
        _element(
            q[e],
            v[e],
            shape[e],
            ref[e],
            weights[e],
            abd[e],
            offset[e],
            pressure[e],
            phi[e],
            variable,
            op,
            f[e],
            K[e],
            cache[e],
        )


@parallel
def _initial_work(shape, reference, weights, stiffness, thermal, dofs, blocks):
    # At zero displacement and zero pressure, each Hessian is linear
    # in the six frozen resultants. Contract their angular coefficients
    # only after pulling the six unit Hessians back to this station.
    for e in prange(len(blocks)):
        x = np.zeros(18)
        abd = np.zeros((6, 6))
        pressure = np.zeros(2)
        offset = np.zeros(6)
        g = np.empty(18)
        H = np.empty((18, 18))
        basis = np.zeros((len(shape[e]) * 6, 36, 36))
        coefficients = np.empty((len(dofs[e]), len(basis)))
        strain = np.empty(6)
        derivative = np.empty((6, 36))
        for q in range(len(shape[e])):
            for j in range(6):
                offset[j] = -1.0
                energy.hessian(x, reference[e, q], abd, offset, pressure, g, H)
                offset[j] = 0.0
                a = basis[q * 6 + j]
                _stiffness_block(H, shape[e, q], 1.0, a)
                _complete(a)
                # The gradient for one unit resultant is the corresponding
                # row of the linear strain operator at the same point.
                derivative[j, :] = 0.0
                _force_block(g, shape[e, q], 1.0, derivative[j].reshape(3, 12))
            for t in range(len(dofs[e])):
                _strain_work(derivative, dofs[e, t], strain)
                for i in range(6):
                    stress = -thermal[e, i]
                    for j in range(6):
                        stress += stiffness[e, i, j] * strain[j]
                    coefficients[t, q * 6 + i] = weights[e, q, t] * stress
        np.dot(coefficients, basis.reshape(len(basis), 36 * 36), blocks[e])


@jit(inline="always")
def _strain_work(derivative, dofs, strain):
    for i in range(6):
        value = 0.0
        for j in range(36):
            value += derivative[i, j] * dofs[j]
        strain[i] = value


def initial_work(local, shape, reference, weights, abd, offset, phi):
    """Use the unit-resultant gradients and Hessians on a pressure-free strip."""
    ne, points = shape.shape[:2]
    angles = len(phi)
    ref, _ = energy.normalize(reference, np.zeros(ne))
    if weights.ndim == 2:
        weights = np.broadcast_to(weights[..., None] / angles, (ne, points, angles))
    values = phi.reshape(3 * angles, -1) @ local.reshape(ne, 12, -1).swapaxes(-1, -2)
    blocks = np.empty((ne, angles, 36 * 36))
    _initial_work(
        shape.reshape(ne, points, 9, 12),
        ref,
        weights,
        abd,
        offset,
        values.reshape(ne, angles, 36),
        blocks,
    )
    return blocks.reshape(ne, angles, 36, 36)


def _evaluate(op, q, shape, ref, weights, abd, offset, pressure, phi, v=None):
    count, points = shape.shape[:2]
    angles, _, width = phi.shape[-3:]
    variable = phi.ndim == 5
    ref, pressure = energy.normalize(ref, pressure)
    # Broadcast shared data as views. In particular, never copy the angular
    # basis over the mesh or a uniform thermal load over every angle.
    grid = count, points, angles
    if weights.ndim == 2:
        weights = weights[..., None] / angles
    if offset.ndim == 2:
        offset = offset[:, None, None, :]
    if v is None:
        v = q
    size = 12 * width if op == _TANGENT else 0
    rows = (points * angles if variable else angles) if op == _BLOCKS else 0
    f = np.zeros((count, 12, width))
    K = np.zeros((count, size, size))
    cache = np.empty((count, rows, 36, 36))
    _assemble(
        q.reshape(count, 12, width),
        v.reshape(count, 12, width),
        shape.reshape(count, points, 9, 12),
        ref,
        np.broadcast_to(weights, grid),
        abd,
        np.broadcast_to(offset, (*grid, 6)),
        pressure,
        np.broadcast_to(phi, (*grid, 3, width)),
        variable,
        op,
        f,
        K,
        cache,
    )
    return f.reshape(q.shape), K, cache


def derivatives(q, shape, ref, weights, abd, offset, pressure, phi):
    """Evaluate all harmonics using the same pressure potential as order zero."""
    f, K, _ = _evaluate(_TANGENT, q, shape, ref, weights, abd, offset, pressure, phi)
    return f, K


def residual(q, shape, ref, weights, abd, offset, pressure, phi):
    """Evaluate only the forces for a trial step."""
    return _evaluate(_FORCE, q, shape, ref, weights, abd, offset, pressure, phi)[0]


def product(q, v, shape, ref, weights, abd, offset, pressure, phi):
    """Apply the point stiffness to a direction without forming the element matrix."""
    return _evaluate(_ACTION, q, shape, ref, weights, abd, offset, pressure, phi, v)[0]


def meridian_blocks(q, shape, ref, weights, abd, offset, pressure, phi):
    """Return one 36×36 stiffness per angular row, before projecting onto waves.

    A fixed rule shares each angle along the meridian. For a varying rule
    the row index runs over stations first, then angles within each station.
    An offset of shape (elements, stations, angles, 6) holds a separate
    negative prestress at every point of the unloaded reference surface.
    """
    return _evaluate(_BLOCKS, q, shape, ref, weights, abd, offset, pressure, phi)[2]
