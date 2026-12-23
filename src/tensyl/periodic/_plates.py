"""Kirchhoff–Love patches for a repeating grid of elastic blades.

Open cubic B-splines give continuous first derivatives. All lengths are
scaled by the longest cell dimension. Stress is scaled by Young's modulus.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse as sp
from scipy.interpolate import BSpline
from scipy.linalg import solve
from scipy.special import roots_legendre


class Axis:
    """Open uniform cubic splines. Use exact elastic quadrature and integrate
    geometry/prestress products with five points per polynomial span."""

    def __init__(self, start, length, spans):
        ends = np.linspace(start, start + length, spans + 1)
        knots = np.r_[[ends[0]] * 3, ends, [ends[-1]] * 3]
        self.n = spans + 3
        self.B = BSpline(knots, np.eye(self.n), 3)
        g, w = roots_legendre(5)
        self.x = (ends[:-1, None] + (g + 1) * length / (2 * spans)).ravel()
        self.w = np.tile(w * length / (2 * spans), spans)
        self.eval = [sp.csr_matrix(self.B(self.x, i)) for i in range(3)]
        self.edge = np.array([[self.B(s, i) for i in (0, 1)] for s in ends[[0, -1]]])
        greville = (knots[1:-3] + knots[2:-2] + knots[3:-1]) / 3
        self.linear = greville
        self.square = solve(self.B(greville), greville**2)


def sym(m):
    return ((m + m.conj().T) * 0.5).tocsc()


def weighted(X, w):
    return X.multiply(w[:, None]).tocsr()


class Plate:
    """One Kirchhoff-Love plate, displacement components in global coordinates.
    Local axes a,b, transverse displacement c. Elasticity and the gradient
    contribution of initial membrane stress use the first and second
    variations of plate energy. See the periodic section handbook."""

    def __init__(self, A: Axis, B: Axis, axes: tuple[int, int, int], t: float, Q):
        self.A, self.B, self.axes, self.t = A, B, axes, t
        self.size = 3 * A.n * B.n
        self.weight = np.kron(A.w, B.w)
        self.area = self.weight.sum()
        self.xy = (np.repeat(A.x, B.x.size), np.tile(B.x, A.x.size))
        self.Ds = {
            (i, j): sp.kron(A.eval[i], B.eval[j], format="csr")
            for i, j in [(1, 0), (0, 1), (2, 0), (0, 2), (1, 1)]
        }
        x, y = self.Ds[1, 0], self.Ds[0, 1]

        def comp(k, mat):
            return sp.kron(sp.csr_matrix(np.eye(3)[axes[k]][None, :]), mat, format="csr")

        self.strain = sp.vstack([comp(0, x), comp(1, y), comp(0, y) + comp(1, x)], format="csr")
        self.curv = -sp.vstack(
            [
                comp(2, self.Ds[2, 0]),
                comp(2, self.Ds[0, 2]),
                comp(2, 2 * self.Ds[1, 1]),
            ],
            format="csr",
        )
        self.Q = Q
        weight = sp.kron(self.Q, sp.diags(self.weight), format="csr")
        self.K = sym(
            t * (self.strain.T @ weight @ self.strain)
            + t**3 / 12 * (self.curv.T @ weight @ self.curv)
        )

    def stress(self, q, offset=0.0):
        """Return normalized plate stresses (aa, bb, ab) by station and basis."""
        if abs(offset) > self.t / 2:
            raise ValueError("stress coordinate is outside this plate")
        strain = self.strain @ q
        if offset:
            strain += offset * (self.curv @ q)
        return (self.Q @ strain.reshape(3, -1)).reshape(3, -1, *q.shape[1:])

    def geometric(self, q):
        nx, ny, nxy = self.stress(q) * self.weight * self.t
        x, y = self.Ds[1, 0], self.Ds[0, 1]
        g = (
            x.T @ weighted(x, nx)
            + y.T @ weighted(y, ny)
            + x.T @ weighted(y, nxy)
            + y.T @ weighted(x, nxy)
        )
        return sp.kron(sp.eye(3), sym(g), format="csc")

    def edge(self, k, axis, side=0, deriv=0):
        # Exact trace coefficients along an entire shared line.
        t = sp.csr_matrix(np.eye(3)[k][None, :])
        op = (
            sp.kron(self.A.edge[side, deriv][None, :], sp.eye(self.B.n))
            if axis == 0
            else sp.kron(sp.eye(self.A.n), self.B.edge[side, deriv][None, :])
        )
        return sp.kron(t, op, format="csr")

    def trial(self):
        """Prescribe unit strains and curvatures for inward ribs.

        The cell depth coordinate points into the ribs. The assembled
        basis reverses the three curvature columns for outward ribs.
        """
        n = self.size // 3
        p = np.zeros((3, n))
        p2 = p.copy()
        a, b, _ = self.axes
        p[a], p[b] = (
            np.repeat(self.A.linear, self.B.n),
            np.tile(self.B.linear, self.A.n),
        )
        p2[a], p2[b] = (
            np.repeat(self.A.square, self.B.n),
            np.tile(self.B.square, self.A.n),
        )
        x, y, d = p
        u, v, w = np.zeros((3, n, 6))
        u[:, 0] = x
        v[:, 1] = y
        u[:, 2] = 0.5 * y
        v[:, 2] = 0.5 * x
        u[:, 3] = -d * x
        v[:, 4] = -d * y
        u[:, 5] = -0.5 * d * y
        v[:, 5] = -0.5 * d * x
        w[:, 3] = 0.5 * p2[0]
        w[:, 4] = 0.5 * p2[1]
        w[:, 5] = 0.5 * x * y
        return np.vstack([u, v, w])
