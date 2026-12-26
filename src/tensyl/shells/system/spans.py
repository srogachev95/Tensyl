"""Independent shell interiors with common retained junction coordinates.

Haynsworth, Linear Algebra Appl. 1 (1968), 73–81. Block congruence
preserves inertia only if the eliminated block is nonsingular. A bad
interior pivot triggers a full solve/check, never a ring-only verdict.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_solve_banded, cholesky_banded, eigh, solve
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import MatrixRankWarning, eigsh, spsolve


def reduce_field(T, physical):
    """Recover displacement coordinates by least squares. Forces use T adjoint directly."""
    adjoint = T.conjugate().T
    rhs = adjoint @ physical
    # The ordinary support/pole map has at most one entry per row.
    if np.all(np.diff(T.tocsr().indptr) <= 1):
        return rhs / np.asarray(T.conjugate().multiply(T).sum(axis=0)).ravel()
    return full_solve((adjoint @ T).tocsc(), rhs)


def scatter(indices, blocks, size):
    """Accumulate element matrices, including all branches sharing an end."""
    rows = np.broadcast_to(indices[:, :, None], blocks.shape)
    cols = np.broadcast_to(indices[:, None, :], blocks.shape)
    a = coo_matrix((blocks.ravel(), (rows.ravel(), cols.ravel())), shape=(size, size))
    result = a.tocsc()
    result.eliminate_zeros()
    return result


def _band(a):
    i, j = a.nonzero()
    keep = i >= j
    i, j = i[keep], j[keep]
    data = np.zeros((1 + np.max(i - j, initial=0), a.shape[0]), dtype=a.dtype)
    if len(i):
        data[i - j, j] = np.asarray(a[i, j]).ravel()
    return data


def full_solve(a, b):
    """General fallback, including nonsymmetric follower-load derivatives."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", MatrixRankWarning)
        try:
            x = spsolve(a, b)
        except MatrixRankWarning as e:
            raise np.linalg.LinAlgError("Singular constrained tangent.") from e
    if not np.isfinite(x).all():
        raise np.linalg.LinAlgError("Nonfinite displacement correction.")
    return x


def symmetric(a, tolerance=2e-11):
    delta = a - a.getH()
    return np.linalg.norm(delta.data) <= tolerance * np.linalg.norm(a.data)


def smallest(a):
    """Smallest algebraic eigenpair of a diagonally scaled full operator."""
    d = np.abs(a.diagonal())
    s = 1 / np.sqrt(np.where(d > 0, d, 1.0))
    m = diags(s) @ a @ diags(s)
    if m.shape[0] <= 480:
        w, v = eigh(m.toarray(), subset_by_index=(0, 0))
    else:
        w, v = eigsh(m, k=1, which="SA", tol=1e-10, maxiter=50000)
    return float(w[0]), s * v[:, 0]


@dataclass(frozen=True)
class Partition:
    """Indices in the constrained matrix. Interiors must have no cross-edges."""

    inside: tuple[np.ndarray, ...]
    rings: np.ndarray

    def reduce(self, a, b=None):
        """Return Schur matrix, reduced RHS and factors for back substitution."""
        j = self.rings
        reduced = a[j][:, j].toarray()
        rhs = None if b is None else b[j].copy()
        factors = []
        for i in self.inside:
            if not len(i):
                continue
            block = a[i]
            link = block[:, j]
            cols = np.flatnonzero(np.diff(link.indptr))
            coupling = link[:, cols].toarray()
            L = cholesky_banded(_band(block[:, i]), lower=True)
            if len(cols):
                transfer = cho_solve_banded((L, True), coupling)
                reduced[np.ix_(cols, cols)] -= coupling.conj().T @ transfer
            if b is not None:
                rhs[cols] -= coupling.conj().T @ cho_solve_banded((L, True), b[i])
                factors.append((i, j[cols], L, coupling))
        return reduced, rhs, factors

    def solve(self, a, b):
        """Eliminate positive interiors and recover the complete correction."""
        if not symmetric(a) or len(self.rings) > 256:
            return full_solve(a, b)
        try:
            S, rhs, factors = self.reduce(a, b)
            result = np.empty_like(b, dtype=np.result_type(a.dtype, b.dtype))
            if self.rings.size:
                result[self.rings] = solve(S, rhs, assume_a="her")
            for i, j, L, coupling in factors:
                result[i] = cho_solve_banded((L, True), b[i] - coupling @ result[j])
            if np.linalg.norm(a @ result - b) <= 1e-8 * np.linalg.norm(b):
                return result
        except np.linalg.LinAlgError:
            pass
        return full_solve(a, b)

    def positive(self, a):
        """Test all physical coordinates, including modes with zero ring motion."""
        if not symmetric(a):
            raise ValueError("Nonsymmetric pressure work needs a divergence check.")
        # The sign check needs no back substitution. A 512 by 512
        # Schur block costs 2 MiB in real arithmetic. Keep the sparse
        # search for larger junctions and unusually long spans.
        n = len(self.rings)
        link_bytes = max(map(len, self.inside), default=0) * n * a.dtype.itemsize
        if n > 512 or (n > 256 and 2 * link_bytes > 128 * 1024**2):
            return smallest(a)[0] > 0
        try:
            S, _, _ = self.reduce(a.tocsc())
            if S.size:
                np.linalg.cholesky(S)
        except np.linalg.LinAlgError:
            # The failing principal block alone supplies a nonpositive direction.
            return False
        return True
