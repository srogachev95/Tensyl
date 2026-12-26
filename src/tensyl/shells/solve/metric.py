"""Elastic reference scaling for coupled solves and stability calculations."""

import numpy as np
from scipy.linalg import cholesky_banded, get_blas_funcs

from tensyl.shells.element import harmonics
from tensyl.shells.system.band import Band
from tensyl.shells.system.fourier import evaluate, polynomial, restriction

dtbsv = get_blas_funcs("tbsv", dtype=np.float64)
ztbsv = get_blas_funcs("tbsv", dtype=np.complex128)
dtbmv = get_blas_funcs("tbmv", dtype=np.float64)
ztbmv = get_blas_funcs("tbmv", dtype=np.complex128)


class Metric:
    """Per-order Cholesky map T such that Tᵀ K(reference) T = I.

    The physical field uses real coefficients (cos, sin) while each
    12-wide elastic band acts on the complex coefficient cos - i sin.
    Nonconstant waves have mean square one half.
    """

    def __init__(self, base, case, orders, *, omit_constant=False, space=None):
        m = base._mesh
        coefficients = polynomial(base, np.zeros(m.size), case, 0.0)
        self.core = 2 * len(orders) - 1
        self.columns = self.core if space is None else space.width
        self.raw = (m.size, self.columns)
        self.blocks = []
        free = np.ones(self.raw, dtype=bool)
        for j, n in enumerate(orders):
            conditions = restriction(base, case, n)
            band = evaluate(coefficients, n, conditions)
            L = cholesky_banded(band, lower=True, check_finite=True)
            c = 2 * j - 1 if j else 0
            free[conditions.fixed, c : c + (2 if j else 1)] = False
            self.blocks.append((conditions, np.asfortranarray(L)))
        self.extra = None
        if space is not None and space.knots:
            # Every added function is L2-orthogonal to the retained waves.
            # By periodic integration by parts this also decouples every
            # derivative product in the uniform reference energy.
            free[restriction(base, case, 3).fixed, self.core :] = False
            count = space.width - self.core
            ids = (m.indices[:, :, None] * count + np.arange(count)).reshape(len(m.indices), -1)
            blocked = np.flatnonzero(~free[:, self.core :].ravel())
            band = Band(ids, m.size * count, blocked)
            zeros = np.zeros_like(ids, dtype=float)
            args = space.args(base._args(case, 0.0))
            _, K = harmonics.derivatives(zeros, *args, phi=space.phi[:, :, self.core :])
            self.extra = np.asfortranarray(cholesky_banded(band.assemble(K), lower=True))
        if omit_constant:
            free[:, 0] = False
        self.free = free
        self.size = int(free.sum())

    def expand(self, v):
        q = np.zeros(self.raw)
        q[self.free] = v
        for j, (bc, L) in enumerate(self.blocks):
            if j:
                c = 2 * j - 1
                x = ztbsv(len(L) - 1, L, q[:, c] - 1j * q[:, c + 1], lower=1, trans=2)
                x = bc.expand(x) * np.sqrt(2.0)
                q[:, c] = x.real
                q[:, c + 1] = -x.imag
            else:
                q[:, 0] = dtbsv(len(L) - 1, L, q[:, 0], lower=1, trans=1)
        self._tail(q, 1)
        return q

    def reduce(self, amplitude):
        """Return the acreage energy coordinates of an admissible physical mode."""
        q = amplitude.copy()
        # Pole ties have already been condensed into the free stiffness.
        # Drop their dependent values before multiplying by its factor.
        q[~self.free] = 0.0
        for j, (_, L) in enumerate(self.blocks):
            if j:
                c = 2 * j - 1
                x = ztbmv(len(L) - 1, L, q[:, c] - 1j * q[:, c + 1], lower=1, trans=2)
                q[:, c] = x.real / np.sqrt(2.0)
                q[:, c + 1] = -x.imag / np.sqrt(2.0)
            else:
                q[:, 0] = dtbmv(len(L) - 1, L, q[:, 0], lower=1, trans=1)
        if self.extra is not None:
            L, z = self.extra, q[:, self.core :]
            z[:] = dtbmv(len(L) - 1, L, z.ravel(), lower=1, trans=1).reshape(z.shape)
        return q[self.free]

    def _tail(self, q, trans):
        L = self.extra
        if L is not None:
            z = q[:, self.core :]
            z[:] = dtbsv(len(L) - 1, L, z.ravel(), lower=1, trans=trans).reshape(z.shape)

    def constrain(self, w, *, keep_fixed=False):
        w = w.copy()
        for j, (bc, _) in enumerate(self.blocks):
            if j:
                c = 2 * j - 1
                for a, b, ratio in bc.ties:
                    w[a, c + 1] += ratio.imag * w[b, c]
                    w[a, c] -= ratio.imag * w[b, c + 1]
        if not keep_fixed:
            w[~self.free] = 0.0
        return w

    def adjoint(self, w):
        y = self.constrain(w)
        for j, (_, L) in enumerate(self.blocks):
            if j:
                c = 2 * j - 1
                x = np.sqrt(2.0) * ztbsv(len(L) - 1, L, y[:, c] - 1j * y[:, c + 1], lower=1)
                y[:, c] = x.real
                y[:, c + 1] = -x.imag
            else:
                y[:, 0] = dtbsv(len(L) - 1, L, y[:, 0], lower=1)
        self._tail(y, 0)
        return y[self.free]

    def squares(self, v):
        weights = np.zeros(self.raw)
        weights[self.free] = v**2
        weights = weights.sum(axis=0)
        return np.r_[weights[0], weights[1 : self.core : 2] + weights[2 : self.core : 2]]

    def fractions(self, v):
        weights = self.squares(v)
        return weights / np.dot(v, v)
