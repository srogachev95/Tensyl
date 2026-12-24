"""Assemble local work in the narrow Hermitian band of the meridian."""

from __future__ import annotations

from functools import cached_property

import numpy as np
from scipy.linalg import solve_banded, solveh_banded


class Band:
    """Column-major lower band indices for adjacent nodal groups.

    Numbering along the meridian bounds the bandwidth independently of
    element count. A bin sum assembles each lower triangular coefficient
    once, including duplicate contributions at interfaces.
    """

    def __init__(self, indices: np.ndarray, size: int, fixed: np.ndarray):
        self.indices = indices
        self.fixed = fixed
        self.size = size
        self.width = int(np.max(indices[:, -1] - indices[:, 0])) + 1

    @cached_property
    def _triangle(self) -> tuple[np.ndarray, np.ndarray]:
        return np.tril_indices(self.indices.shape[1])

    @cached_property
    def bins(self) -> np.ndarray:
        """Defer quadratic storage until an assembled tangent is requested."""
        i, j = self._triangle
        indices = self.indices
        if self.width == indices.shape[1]:
            return ((i - j) * self.size + indices[:, j]).ravel()
        col = indices[:, j]
        return ((indices[:, i] - col) * self.size + col).ravel()

    @cached_property
    def mask(self) -> np.ndarray:
        blocked = np.zeros(self.size + self.width, dtype=bool)
        blocked[self.fixed] = True
        return blocked[np.arange(self.width)[:, None] + np.arange(self.size)] | blocked[: self.size]

    def scatter(self, local):
        """Assemble a force vector, retaining constrained reactions."""
        return np.bincount(self.indices.ravel(), weights=local.ravel(), minlength=self.size)

    def assemble(self, local, *, diagonal=1.0):
        """Assemble a real symmetric or complex Hermitian element tangent."""
        i, j = self._triangle
        values = local[:, i, j].ravel()
        real = np.bincount(self.bins, weights=values.real, minlength=self.width * self.size)
        if np.iscomplexobj(values):
            real = real + 1j * np.bincount(self.bins, weights=values.imag, minlength=real.size)
        band = real.reshape(self.width, self.size)
        band[self.mask] = 0.0
        band[0, self.fixed] = diagonal
        return band


def multiply(band, vector):
    """Multiply a Hermitian lower band by a single vector."""
    out = band[0] * vector
    for i in range(1, len(band)):
        out[i:] += band[i, :-i] * vector[:-i]
        out[:-i] += band[i, :-i].conj() * vector[i:]
    return out


def solve(band, rhs):
    """Try Cholesky first. Permit pivoting at an indefinite Newton iterate."""
    try:
        return solveh_banded(band, rhs, lower=True, check_finite=False), True
    except np.linalg.LinAlgError:
        width = len(band) - 1
        full = np.zeros((2 * width + 1, band.shape[1]), dtype=band.dtype)
        full[width:] = band
        for i in range(1, width + 1):
            full[width - i, i:] = band[i, :-i].conj()
        return solve_banded((width, width), full, rhs, check_finite=False), False
