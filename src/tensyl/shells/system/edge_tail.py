"""Evaluate periodic B3/3! and B4/4! after removing resolved Fourier orders.

The Bernoulli convention is the one used by angular.jets. Subtracting
nearly identical physical values can lose the last independent column.
Use the tail integral away from a knot and integrate the Dirichlet
kernel four times close to it. See the six-land validation chapter.
"""

from functools import lru_cache
from math import factorial

import numpy as np
from scipy.special import roots_laguerre, zeta

TAU = 2 * np.pi


@lru_cache(maxsize=32)
def _series(m):
    # For u=m*x expand m^3 times the B4 tail. Its fourth derivative
    # is the Dirichlet kernel of order m-1 divided by m.
    freq = TAU * np.arange(1, m) / m
    a = np.zeros(36)
    a[0] = -2 * m**3 * zeta(4, m) / TAU**4
    a[2] = m * zeta(2, m) / TAU**2
    a[3] = -1 / 12
    a[4] = (2 * m - 1) / (24 * m)
    for i in range(6, len(a), 2):
        a[i] = 2 * (-1) ** (i // 2) * np.sum(freq ** (i - 4)) / (m * factorial(i))
    return tuple(np.polynomial.polynomial.polyder(a, i) for i in range(4))


@lru_cache(maxsize=32)
def _rule(m):
    t, w = roots_laguerre(64)
    powers = np.arange(4, 0, -1)
    coeff = w[:, None] * t[:, None] ** (powers - 1) / [6, 2, 1, 1]
    return np.exp(-t / m), coeff * np.array([-2, -2j, 2, 2j]) / (TAU * m) ** powers


def remainder(y, n):
    """Four derivatives starting at order zero on the unit period, with one-sided B1."""
    m = n + 1
    x = np.minimum(y, 1 - y).ravel()
    result = np.empty((len(x), 4))
    near = m * x < 0.6
    for i, a in enumerate(_series(m)):
        result[near, i] = np.polynomial.polynomial.polyval(m * x[near], a) / m ** (3 - i)
    nodes, coeff = _rule(m)
    far = np.flatnonzero(~near)
    for start in range(0, len(far), 4096):
        indices = far[start : start + 4096]
        theta = TAU * x[indices, None]
        kernel = np.exp(1j * m * theta) / (1 - nodes * np.exp(1j * theta))
        result[indices] = (kernel @ coeff).real
    result[y.ravel() > 0.5, 1::2] *= -1
    return result.reshape(*y.shape, 4)


def removed(orders, repeat, phase, copies, cutoff):
    """Remove only waves that lie in the retained span after phase mixing."""
    if cutoff < 96:
        return 0
    waves = set(orders)
    for n in range(1, cutoff // repeat + 1):
        if phase and n % copies not in (phase, copies - phase):
            continue
        if n * repeat not in waves:
            return n - 1
    return cutoff // repeat
