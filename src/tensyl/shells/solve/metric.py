"""Elastic reference scaling for coupled solves and stability calculations."""

import numpy as np
from scipy.linalg import cholesky_banded, get_blas_funcs

from tensyl.core.compiled import jit
from tensyl.shells.element import harmonics
from tensyl.shells.system import families
from tensyl.shells.system.band import Band
from tensyl.shells.system.fourier import evaluate, polynomial, restriction

dtbmv = get_blas_funcs("tbmv", dtype=np.float64)
ztbmv = get_blas_funcs("tbmv", dtype=np.complex128)


@jit
def _triangular(L, x, transpose):
    # Lower band stored by column. For the adjoint solve the current
    # entry is final before it updates the rows below it.
    n, width = L.shape
    if transpose:
        for j in range(n - 1, -1, -1):
            value = x[j]
            for d in range(1, min(width, n - j)):
                value -= L[j, d].conjugate() * x[j + d]
            x[j] = value / L[j, 0].real
    else:
        for j in range(n):
            x[j] /= L[j, 0].real
            for d in range(1, min(width, n - j)):
                x[j + d] -= L[j, d] * x[j]


@jit
def _apply(q, constant, waves, extra, transpose):
    _triangular(constant, q[:, 0], transpose)
    x = np.empty(len(q), dtype=np.complex128)
    for j in range(len(waves)):
        c = 1 + j * 2
        for i in range(len(q)):
            x[i] = complex(q[i, c], -q[i, c + 1])
        _triangular(waves[j], x, transpose)
        for i in range(len(q)):
            q[i, c] = np.sqrt(2.0) * x[i].real
            q[i, c + 1] = -np.sqrt(2.0) * x[i].imag
    if extra is not None:
        tail = q[:, 1 + 2 * len(waves) :]
        y = tail.flatten()
        _triangular(extra, y, transpose)
        tail[:] = y.reshape(tail.shape)


class Metric:
    """Per-order Cholesky map T such that Tᵀ K(reference) T = I.

    The physical field uses real coefficients (cos, sin) while each
    12-wide elastic band acts on the complex coefficient cos - i sin.
    Nonconstant waves have mean square one half.
    """

    def __init__(self, base, case, orders, *, omit_constant=False, space=None, separate=False):
        m = base._mesh
        coefficients = polynomial(base, np.zeros(m.size), case, 0.0)
        self.core = 2 * len(orders) - 1
        self.columns = self.core if space is None else space.width
        self.raw = (m.size, self.columns)
        self.blocks = []
        self.waves = np.empty((len(orders) - 1, m.size, base._band.width), complex)
        self.ties = []
        free = np.ones(self.raw, dtype=bool)
        for j, n in enumerate(orders):
            conditions = restriction(base, case, n)
            band = evaluate(coefficients, n, conditions)
            L = cholesky_banded(band, lower=True, check_finite=True)
            c = 2 * j - 1 if j else 0
            free[conditions.fixed, c : c + (2 if j else 1)] = False
            if j:
                self.waves[j - 1] = L.T
                L = self.waves[j - 1].T
                for a, b, ratio in conditions.ties:
                    self.ties.append((c, a, b, ratio.imag))
            self.blocks.append(L)
        self.constant = self.blocks[0].T
        self.extra = None
        if space is not None and space.knots:
            # Every added function is L2-orthogonal to the retained waves.
            # By periodic integration by parts this also decouples every
            # derivative product in the uniform reference energy.
            free[restriction(base, case, 3).fixed, self.core :] = False
            space.restrain_normal(free, False)
            count = space.width - self.core
            blocked = np.flatnonzero(~free[:, self.core :].ravel())
            args = base._args(case, 0.0)
            phi = space.phi[:, :, self.core :]
            if space.released or separate:
                # The reference is the uniform unloaded acreage. Share
                # its meridian integral across all angular quadrature
                # points and scatter one chunk of elements at a time.
                ne = len(m.indices)
                H = harmonics.meridian_blocks(np.zeros((ne, 12)), *args, phi=np.ones((1, 3, 1)))
                phases = (phi * np.sqrt(space.weights[:, None, None]))[None]
                terms = [(slice(None), H, phases)]
                K = families.assemble(terms, m.indices, count, blocked, diagonal=1.0)
            else:
                ids = (m.indices[:, :, None] * count + np.arange(count)).reshape(len(m.indices), -1)
                band = Band(ids, m.size * count, blocked)
                _, local = harmonics.derivatives(
                    np.zeros_like(ids, dtype=float), *space.args(args), phi=phi
                )
                K = band.assemble(local)
            self.extra = np.asfortranarray(cholesky_banded(K, lower=True, overwrite_ab=True))
        if omit_constant:
            free[:, 0] = False
        self.free = free
        self.size = int(free.sum())

    def expand(self, v):
        q = np.zeros(self.raw)
        q[self.free] = v
        _apply(q, self.constant, self.waves, self.extra.T if self.extra is not None else None, True)
        for c, a, b, r in self.ties:
            q[b, c] = r * q[a, c + 1]
            q[b, c + 1] = -r * q[a, c]
        return q

    def reduce(self, amplitude):
        """Return the acreage energy coordinates of an admissible physical mode."""
        q = amplitude.copy()
        # Pole ties have already been condensed into the free stiffness.
        # Drop their dependent values before multiplying by its factor.
        q[~self.free] = 0.0
        for j, L in enumerate(self.blocks):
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

    def constrain(self, w, *, keep_fixed=False):
        w = w.copy()
        for c, a, b, r in self.ties:
            w[a, c + 1] += r * w[b, c]
            w[a, c] -= r * w[b, c + 1]
        if not keep_fixed:
            w[~self.free] = 0.0
        return w

    def adjoint(self, w):
        y = self.constrain(w)
        _apply(
            y, self.constant, self.waves, self.extra.T if self.extra is not None else None, False
        )
        return y[self.free]

    def squares(self, v):
        weights = np.zeros(self.raw)
        weights[self.free] = v**2
        weights = weights.sum(axis=0)
        return np.r_[weights[0], weights[1 : self.core : 2] + weights[2 : self.core : 2]]

    def fractions(self, v):
        weights = self.squares(v)
        return weights / np.dot(v, v)
