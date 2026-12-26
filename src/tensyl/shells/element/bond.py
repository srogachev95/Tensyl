"""Radial correction inside a straight cylindrical land at finite rotation.

The panel fixes the tangent plane. Across the bond the land can stretch
and shear independently. Carry its required radial slope into the land
without a kink along the next meridian element boundary. See the
longitudinal edge derivation in docs/theory/shell-energy.md.
"""

import numpy as np

from tensyl.shells.element.mesh import hermite_basis


def _mixed(x, y):
    """Product rule for a value, two variations and their mixed derivative."""
    return np.stack(
        (
            x[0] * y[0],
            x[1] * y[0] + x[0] * y[1],
            x[2] * y[0] + x[0] * y[2],
            x[3] * y[0] + x[1] * y[2] + x[2] * y[1] + x[0] * y[3],
        )
    )


def _product(x, y):
    """The first axis stores value and first two arc length derivatives."""
    return np.stack(
        (
            _mixed(x[0], y[0]),
            _mixed(x[1], y[0]) + _mixed(x[0], y[1]),
            _mixed(x[2], y[0]) + 2 * _mixed(x[1], y[1]) + _mixed(x[0], y[2]),
        )
    )


def _inverse(x):
    f, a, b, ab = x[0]
    r = 1 / f
    y = np.stack((r, -(r**2) * a, -(r**2) * b, 2 * r**3 * a * b - r**2 * ab))
    y1 = -_mixed(y, _mixed(x[1], y))
    y2 = -_mixed(y, _mixed(x[2], y) + 2 * _mixed(x[1], y1))
    return np.stack((y, y1, y2))


def _correction(data, radius, length, t):
    # The chart needs the second axial derivative of the edge tangent,
    # so retain the third derivative of the displacement in this element.
    third = np.broadcast_to([12.0, 6.0, -12.0, 6.0], (len(t), 4))
    shape = np.stack((*hermite_basis(t, 0.0), third))
    shape *= [1, length, 1, length]
    shape /= length ** np.arange(4.0)[:, None, None]
    trace = np.einsum("sti,v...ij->sv...tj", shape, data)
    u, w, v, radial, g0, h0, g1, h1 = np.moveaxis(trace[:3], -1, 0)
    z, d, a = np.moveaxis(trace[1:, ..., :3], -1, 0)
    axial = z.copy()
    axial[0, 0] += 1
    hoop = h0 + w / radius
    hoop[0, 0] += 1
    raw = radial - v / radius
    area = _product(axial, hoop) - _product(a, g0)
    other = area + _product(axial, h1 - h0) - _product(a, g1 - g0)
    if not np.all((axial[0, 0] > 0) & (area[0, 0] > 0) & (other[0, 0] > 0)):
        raise ArithmeticError("The longitudinal bond lost its positive projection.")
    # Recover the two normal parameters from the actual panel tangent.
    # For a smooth displacement both jumps vanish even at large rotation.
    beta = _product(raw, axial) - _product(d, g0)
    psi = _product(hoop, d) - _product(a, raw)
    return _product(_product(beta, h1 - h0) + _product(psi, g1 - g0), _inverse(area))


def _lift(slope, y, width, first, second):
    """Extend the unit edge slope as y (1 - y / width)^2 inside its support."""
    live = (width > 0) & (y < width)
    inv = np.where(live, 1 / np.where(live, width, 1.0), 0)
    q = y * inv
    value = y * (1 - q) ** 2
    dy = (1 - q) * (1 - 3 * q)
    dyy = (6 * q - 4) * inv
    dw = 2 * q**2 * (1 - q)
    ds = dw * first
    dss = dw * second + dyy * (q * first) ** 2
    dsy = -dyy * q * first
    a, b, c = slope
    terms = np.stack(
        (
            a * value,
            b * value + a * ds,
            c * value + 2 * b * ds + a * dss,
            a * dy,
            b * dy + a * dsy,
            a * dyy,
        ),
        axis=-1,
    )
    return np.where(live[:, None], terms, 0)


def lift(data, radius, length, width, s, distance, *, side=1):
    """Return radial corrections in shell field order at paired physical stations.

    Supply (state, direction A, direction B), each with four Hermite
    rows (start value and axial derivative, end value and derivative).
    The eight columns are axial, radial and azimuthal displacement,
    common raw radial slope, panel axial and azimuthal slopes, and land
    axial and azimuthal slopes. Across-edge slopes differentiate the
    components with respect to R theta. The frame spin is added here.

    Distance runs into the land. Use side=-1 where this is decreasing
    azimuth. Results have shape (4, points, 6) with the state, both
    variations and the mixed variation. At a support end the returned
    curvatures are those on the exterior side.
    """
    data = np.asarray(data, dtype=float)
    if data.shape != (3, 4, 8) or not np.isfinite(data).all():
        raise ValueError("Supply three finite sets of four Hermite rows and eight edge traces.")
    if side not in (-1, 1) or not all(0 < x < np.inf for x in (radius, length, width)):
        raise ValueError("Use a positive radius, element length and reach and a signed side.")
    s, y = np.broadcast_arrays(np.atleast_1d(s), distance)
    if s.ndim != 1 or not np.all((s >= 0) & (s <= length) & (y >= 0) & np.isfinite(y)):
        raise ValueError("Sample along this element and into the land.")
    t = s / length
    raw = _correction(np.pad(data, ((0, 1), (0, 0), (0, 0))), radius, length, np.r_[0, 1, t])
    return _extend(raw, radius, length, width, t, y, side)


def _extend(raw, radius, length, width, t, y, side):
    # Match the nodal corrections on the entire support with zero axial
    # slope. The remaining trace vanishes at both nodes. Shrink only its
    # support, so jumps of the raw axial curvature cannot create a crease.
    ends = raw[0, :, :2]
    basis = np.stack(hermite_basis(t, 0.0))[..., ::2]
    basis /= length ** np.arange(3.0)[:, None, None]
    shared = np.einsum("sti,vi->svt", basis, ends)
    result = _lift(shared, y, width, 0.0, 0.0)
    result += _lift(
        raw[:, :, 2:] - shared,
        y,
        4 * width * t * (1 - t),
        4 * width * (1 - 2 * t) / length,
        -8 * width / length**2,
    )
    return result * [side, side, side, radius, radius, side * radius**2]


def traces(q, panel, stock, radius):
    """Extract the eight Hermite traces from the two one-sided angular rules.

    q contains the element's 12 rows of angular coefficients per state
    or direction. On a straight cylinder rows 1, 3 and 5 of each node are
    the physical axial derivatives of rows 0, 2 and 4 respectively.
    """
    q = np.asarray(q)
    nodal = q.reshape(*q.shape[:-2], 2, 3, 2, q.shape[-1]).swapaxes(-3, -2)
    nodes = nodal.reshape(*q.shape[:-2], 4, 3, q.shape[-1])
    common = nodes @ panel[0]
    across = nodes @ panel[1] / radius
    other = nodes @ stock[1] / radius
    if not np.allclose(common, nodes @ stock[0], atol=1e-12, rtol=1e-12) or not np.allclose(
        across[..., 1], other[..., 1], atol=1e-12, rtol=1e-12
    ):
        raise ValueError("The two sides need one displacement and one raw normal slope.")
    return np.concatenate((common, across[..., [1, 0, 2]], other[..., [0, 2]]), axis=-1)


def extension(radius, length, width, t, distance, side):
    """Map the two end corrections and (value, slope, curvature) to shell jets."""
    identity = np.eye(5)
    raw = np.zeros((3, 5, len(t) + 2))
    raw[0, :, :2] = identity[:, :2]
    raw[:, :, 2:] = identity[2:, :, None]
    return _extend(raw, radius, length, width, t, distance, side).transpose(1, 2, 0)


def derivatives(state, radius, length, t):
    """Differentiate the trace once per axial station, before integrating across it."""
    left, right = np.triu_indices(32)
    eye = np.eye(32).reshape(32, 4, 8)
    directions = np.zeros((4, len(left), 4, 8))
    directions[0] = state
    directions[1] = eye[left]
    directions[2] = eye[right]
    raw = _correction(directions, radius, length, np.r_[0, 1, t])
    values = np.empty((4, len(left), len(t), 5))
    values[..., :2] = raw[0, :, :, None, :2]
    values[..., 2:] = raw[..., 2:].transpose(1, 2, 3, 0)
    hessian = np.empty((len(t), 5, 32, 32))
    hessian[:, :, left, right] = values[3].transpose(1, 2, 0)
    hessian[:, :, right, left] = hessian[:, :, left, right]
    jacobian = values[1, left == right].transpose(1, 2, 0)
    return values[0, 0], jacobian, hessian
