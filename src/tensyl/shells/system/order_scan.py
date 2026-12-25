"""Check the sign of each Fourier block before leaving a design's worker."""

import numpy as np

from tensyl.core.compiled import jit
from tensyl.shells.system import cholesky
from tensyl.shells.system.fourier import real_phase, restriction


def constraints(model, cases, orders):
    """Pack the distinct pole and support maps once per chunk.

    The support equations distinguish orders 0, 1, 2 and all higher
    orders. Only cap thrust and the presence of an axial force affect
    which translations a given support layout can restrain.
    """
    lookup = {}
    maps = []
    slots = np.zeros((len(cases), 4), dtype=np.int64)
    keys = sorted({min(order, 3) for order in orders})
    for i, case in enumerate(cases):
        for n in keys:
            key = (bool(case.caps), bool(case.axial_force), n)
            if key not in lookup:
                lookup[key] = len(maps)
                maps.append(restriction(model, case, n))
            slots[i, n] = lookup[key]
    count = max((len(bc.fixed) for bc in maps), default=0)
    fixed = np.full((len(maps), count), -1, dtype=np.int64)
    # At most one regularity relation at each pole.
    pairs = np.full((len(maps), 2, 2), -1, dtype=np.int64)
    ratios = np.zeros((len(maps), 2), dtype=np.complex128)
    for i, bc in enumerate(maps):
        fixed[i, : len(bc.fixed)] = bc.fixed
        for j, (a, b, ratio) in enumerate(bc.ties):
            pairs[i, j, 0], pairs[i, j, 1] = a, b
            ratios[i, j] = ratio
    return (np.asarray(orders, dtype=float), slots, fixed, pairs, ratios, model._mesh.azimuthal)


@jit
def pin(ab, fixed):
    for j in fixed:
        if j < 0:
            break
        for d in range(ab.shape[1]):
            ab[j, d] = 0.0
            if d <= j:
                ab[j - d, d] = 0.0
        ab[j, 0] = 1.0


@jit
def _tie(ab, kept, removed, ratio):
    """Apply the pole congruence to its one incident element before pinning."""
    width = ab.shape[1]
    start = 0 if kept < 6 else len(ab) - width
    square = np.empty((width, width), np.complex128)
    for j in range(width):
        for i in range(j, width):
            v = ab[start + j, i - j]
            square[i, j] = v
            square[j, i] = v.conjugate()
    a, b = kept - start, removed - start
    for i in range(width):
        square[i, a] += ratio * square[i, b]
    for i in range(width):
        square[a, i] += ratio.conjugate() * square[b, i]
    for j in range(width):
        for i in range(j, width):
            ab[start + j, i - j] = square[i, j]


@jit
def _real_band(c, order, phase, ab):
    # Changing both azimuthal coordinates by i changes the sign of
    # odd powers in azimuthal columns. Evaluate in Horner order.
    for j in range(len(ab)):
        sign = -1.0 if phase[j] else 1.0
        for d in range(ab.shape[1]):
            value = c[4, j, d]
            if len(c) == 7:
                value += order * (sign * c[5, j, d] + order * c[6, j, d])
            value = sign * c[3, j, d] + order * value
            value = c[2, j, d] + order * value
            value = sign * c[1, j, d] + order * value
            ab[j, d] = c[0, j, d] + order * value


@jit
def _complex_band(c, order, ties, ratios, ab):
    n2 = order * order
    for j in range(len(ab)):
        for d in range(ab.shape[1]):
            even, odd = c[4, j, d], c[3, j, d]
            if len(c) == 7:
                even += n2 * c[6, j, d]
                odd += n2 * c[5, j, d]
            a = c[0, j, d] + n2 * (c[2, j, d] + n2 * even)
            b = order * (c[1, j, d] + n2 * odd) if d else 0.0
            ab[j, d] = complex(a, b)
    for i in range(len(ties)):
        if ties[i, 0] >= 0:
            _tie(ab, ties[i, 0], ties[i, 1], ratios[i])


@jit
def finite(ab):
    for j in range(len(ab)):
        for d in range(ab.shape[1]):
            if not np.isfinite(ab[j, d]):
                return False
    return True


@jit
def scan(coefficients, restrictions, pair, failed):
    """Fill failed in order. A nonfinite tangent leaves the entire scan indeterminate."""
    orders, slots, fixed, ties, ratios, phase = restrictions
    _, n, width = coefficients.shape
    real = real_phase(coefficients, phase)
    ab = np.empty((n, width))
    hermitian = np.empty((n, width), np.complex128)
    for i in range(len(orders)):
        order = orders[i]
        slot = slots[pair, int(min(order, 3.0))]
        if real and ties[slot, 0, 0] < 0:
            _real_band(coefficients, order, phase, ab)
            pin(ab, fixed[slot])
            if not finite(ab):
                return True
            failed[i] = cholesky.factor(ab) != 0
        else:
            _complex_band(coefficients, order, ties[slot], ratios[slot], hermitian)
            pin(hermitian, fixed[slot])
            if not finite(hermitian):
                return True
            failed[i] = cholesky.factor_complex(hermitian) != 0
    return False
