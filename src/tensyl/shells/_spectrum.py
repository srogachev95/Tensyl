"""Constrained stability operators for a loaded graph of Fourier shells.

See theory/branched-shells.md. All branch actions and stiffnesses use the
same virtual motions as the equilibrium solve, including follower forces.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import linalg
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, splu

from tensyl.shells import _kernel
from tensyl.shells._spans import Partition, scatter, symmetric
from tensyl.shells.resolution import DEFAULT_THRESHOLDS, mode_resolution


@dataclass(frozen=True)
class StageMode:
    """Unit peak sampled displacement, with the phase convention Re(q exp(i n θ))."""

    orders: tuple[int, ...]
    amplitude: np.ndarray
    residual: float
    left_residual: float
    participation: tuple
    peaks: dict
    work: tuple[float, float] | None
    left: np.ndarray
    right: np.ndarray

    @property
    def order(self):
        return self.orders[0] if len(self.orders) == 1 else None


def _parity(p):
    seen = np.zeros(len(p), bool)
    sign = 1
    for i in range(len(p)):
        if seen[i]:
            continue
        sign *= -1
        while not seen[i]:
            seen[i] = True
            sign *= -1
            i = p[i]
    return sign


def _orientation(A):
    """Track real static singularities. No energy criterion on an open edge."""
    try:
        lu = splu(A)
    except RuntimeError as exc:
        raise ArithmeticError("Singular follower-load tangent at a sample.") from exc
    u = lu.U.diagonal()
    phase = np.prod(u / abs(u)) * _parity(lu.perm_r) * _parity(lu.perm_c)
    if abs(phase.imag) > 1e-6:
        raise ArithmeticError("A complex follower-load determinant needs a dynamic analysis.")
    return phase.real > 0


def _scale(A):
    d = np.abs(A.diagonal())
    s = 1 / np.sqrt(np.where(d > 0, d, 1.0))
    return s, (diags(s) @ A @ diags(s)).tocsc()


def _peaks(mesh, orders, v):
    # Search both element ends and Gauss stations. Include the pole.
    x = np.einsum("eqij,ejn->eqin", mesh.shape[:, :, 0], v[mesh.indices])
    ends = v[mesh.indices.reshape(-1, 2, 6)[:, :, ::2]]
    x = np.concatenate([ends[:, :1], x, ends[:, 1:]], axis=1)
    angles = np.arange(max(1, 8 * max(orders))) * 2 * np.pi / max(1, 8 * max(orders))
    phases = np.exp(1j * np.outer(orders, angles))
    u = np.r_[0, (1 + np.polynomial.legendre.leggauss(mesh.quadrature)[0]) / 2, 1]
    peaks = {}
    for part, span in mesh.spans.items():
        a = x[span]
        if len(orders) == 1 and orders[0]:
            # Exact maximum over phase for a single complex wave.
            t = -np.angle((a[..., 0] ** 2).sum(axis=-1)) / (2 * orders[0])
            mag = np.linalg.norm((a[..., 0] * np.exp(1j * t[..., None] * orders[0])).real, axis=-1)
        else:
            mag = np.zeros(a.shape[:2])
            t = np.zeros_like(mag)
            for j in range(len(angles)):
                d = np.linalg.norm((a @ phases[:, j]).real, axis=-1)
                t[d > mag] = angles[j]
                mag = np.maximum(mag, d)
        i, k = np.unravel_index(np.argmax(mag), mag.shape)
        bounds = mesh.assembly.parts[part].stations
        at = bounds[i] + u[k] * (bounds[i + 1] - bounds[i])
        peaks[part] = (float(mag[i, k]), float(at), float(t[i, k] % (2 * np.pi)))
    scale = max(m for m, _, _ in peaks.values())
    if not scale > 0:
        raise ArithmeticError("Unobservable mechanism in attachment coordinates.")
    return v / scale, {k: (m / scale, u, t) for k, (m, u, t) in peaks.items()}


@dataclass
class Block:
    K: Any
    partition: Any
    T: Any
    J: Any
    orders: tuple
    mesh: Any

    def positive(self):
        if symmetric(self.K):
            return self.partition.positive(self.K)
        return _orientation(self.K)

    def mode(self, before=None, *, pencil=None, vector=None):
        A = self.K if pencil is None else pencil
        s, H = _scale(A)
        conservative = symmetric(A)
        if vector is not None:
            y = x = vector / s
        elif conservative:
            if H.shape[0] <= 420:
                _, v = linalg.eigh(H.toarray(), subset_by_index=(0, 0))
            else:
                _, v = eigsh(H, k=1, sigma=0.0, which="LM", tol=1e-11)
            y = x = v[:, 0]
        else:
            u, _, vh = linalg.svd(H.toarray(), full_matrices=False)
            y, x = u[:, -1], vh[-1].conj()
        r = float(np.linalg.norm(H @ x) / np.linalg.norm(x))
        left_error = float(np.linalg.norm(H.getH() @ y) / np.linalg.norm(y))
        right = s * x
        left = s * y
        v = self.J @ (self.T @ right)
        if len(self.orders) > 1:
            v = v.reshape(-1, 2 * len(self.orders) - 1)
            v = np.column_stack([v[:, 0], v[:, 1::2] - 1j * v[:, 2::2]])
        else:
            v = v[:, None]
        amp, peaks = _peaks(self.mesh, self.orders, v)
        parts = mode_resolution(self.mesh, self.orders, amp, DEFAULT_THRESHOLDS)
        work = None
        if before is not None:
            work = (
                float(np.vdot(left, before.K @ right).real),
                float(np.vdot(left, A @ right).real),
            )
        return StageMode(self.orders, amp, r, left_error, tuple(parts), peaks, work, left, right)


class Spectrum:
    """Prepare the fourth-degree Fourier polynomial once per base equilibrium."""

    def __init__(self, state):
        self.state = state
        model = state.model
        self.planar = model.boundary.check(state.case)
        self.coeff = None

    def block(self, n):
        state = self.state
        model = state.model
        m = model._mesh
        c = model.coordinates
        e = state.evaluation
        if n:
            if model.width != 1:
                raise ValueError("Use one coupled test on a nonaxisymmetric equilibrium.")
            if self.coeff is None:
                self.coeff = _kernel.modal_coefficients(
                    e.mapping.local[..., 0],
                    m.shape,
                    m.reference,
                    m.weights,
                    m.abd,
                    m.thermal * state.case.delta_temperature,
                    np.zeros(len(m.indices)),
                )
            k0, k1, k2, k3, k4 = self.coeff.transpose(1, 0, 2, 3)
            local = k0 + n * n * (k2 + n * n * k4) + 1j * n * (k1 + n * n * k3)
            A = scatter(m.indices, local, m.size) - e.work.derivative(n)
            J = e.mapping.derivative(n)
            K = J.getH() @ A @ J + e.mapping.second(e.curvature, n) + c.spring
            if model.restraint is not None:
                K = K + model.restraint.matrix(n)
            orders = (n,)
            T, partition = c.restriction(orders, self.planar, modal=True)
        else:
            K = e.tangent
            J = e.mapping.derivative()
            orders = model.orders
            T, partition = c.restriction(orders, self.planar)
            if e.work.updates:
                partition = Partition((np.arange(T.shape[1]),), np.array([], int))
        return Block((T.getH() @ K @ T).tocsc(), partition, T, J, orders, m)
