"""A common tangent plane with independent stretch and shear at shell joints.

Choose the deformed normal proportional to n - beta*t - psi*h in the
reference meridional, normal and positive azimuthal frame t,n,h. Normality
to the common hoop derivative gives psi. The two sides then independently
satisfy normality to (1+e)t + w*n + g*h by w=beta*(1+e)+psi*g.
"""

from __future__ import annotations

from copy import copy
from dataclasses import dataclass

import numpy as np

_SLOTS = np.array([3, 9])


def slope_correction(y):
    """Slope of each meridian in the common tangent plane."""
    e, b, g, a, d, z = (y[..., i] for i in range(6))
    return b * e + g * (d - b * a) / (1.0 + z)


def _slope(y):
    """Return the correction to beta with its gradient and Hessian.

    Differentiate only six scalars per face of a joint. The last three
    variables are the projections of (u_theta + spin(u))/r onto t,n,h.
    Their angular derivative contributions enter the Fourier tangent.
    """
    e, b, g, a, d, z = np.moveaxis(y, -1, 0)
    # Stay on the orientation-preserving branch of this rotation chart.
    # Propagate a non-finite entry only on the affected candidate so a batch
    # can reject it without abandoning neighboring designs.
    valid = (1.0 + z > 0.0) & ((1.0 + e) * (1.0 + z) > a * g)
    inv = 1.0 / np.where(valid, 1.0 + z, np.nan)
    psi = (d - b * a) * inv
    with np.errstate(divide="ignore", invalid="ignore"):
        slope = np.where(valid, slope_correction(y), np.nan)
    grad = np.stack((b, e - a * g * inv, psi, -b * g * inv, g * inv, -psi * g * inv), axis=-1)
    H = np.zeros((*y.shape, 6), dtype=y.dtype)
    H[..., 0, 1] = 1.0
    H[..., 1, 2] = -a * inv
    H[..., 1, 3] = -g * inv
    H[..., 1, 5] = a * g * inv**2
    H[..., 2, 3] = -b * inv
    H[..., 2, 4] = inv
    H[..., 2, 5] = -psi * inv
    H[..., 3, 5] = b * g * inv**2
    H[..., 4, 5] = -g * inv**2
    H[..., 5, 5] = psi * g * inv**2
    return slope, grad, H + H.swapaxes(-2, -1)


class EdgePlane:
    """Tangent increments on both sides of a bonded edge in its own frame.

    Along the edge the two faces share (a, d, z). Across the edge they
    share the rotation parameter beta while e and g vary independently.
    Order the eight inputs as (a, d, z, beta, e0, g0, e1, g1). Each output
    face is (e, w, g, a, d, z) in the transverse, normal, edge frame.
    """

    _copy = np.eye(8)[[[4, 3, 5, 0, 1, 2], [6, 3, 7, 0, 1, 2]]]

    def __init__(self, coordinates):
        x = np.asarray(coordinates, dtype=float)
        if x.shape != (8,) or not np.isfinite(x).all():
            raise ValueError("Supply eight finite edge coordinates.")
        self.derivatives = self._copy @ x
        slope, grad, H = _slope(self.derivatives)
        if not all(np.isfinite(v).all() for v in (slope, grad, H)):
            raise ArithmeticError("The common edge plane lost its positive projection.")
        self.derivatives[:, 1] += slope
        J = self._copy.copy()
        J[:, 1] += np.einsum("ij,ijk->ik", grad, self._copy)
        self.jacobian = J.reshape(12, 8)
        self.second = self._copy.swapaxes(1, 2) @ H @ self._copy

    def pull(self, force, tangent):
        """Include work of both normal slope forces on the curved constraint."""
        J = self.jacobian
        normal = np.asarray(force).reshape(2, 6)[:, 1]
        return J.T @ force, J.T @ tangent @ J + np.einsum("i,ijk->jk", normal, self.second)


@dataclass(slots=True)
class Joints:
    """Linear extraction of y = D q + A q_theta on incident elements only."""

    elements: np.ndarray
    D: np.ndarray
    A: np.ndarray

    @classmethod
    def build(cls, nodes, spans):
        seams = {s.start for s in spans.values() if s.start}
        if not seams:
            return None
        elements = np.array(sorted(seams.union(i - 1 for i in seams)))
        D = np.zeros((len(elements), 2, 6, 12))
        A = np.zeros_like(D)
        for k, i in enumerate(elements):
            for end in range(2):
                if i + end not in seams:
                    continue
                _, r, tx, tr = nodes[i + end]
                j = end * 6
                D[k, end, :3, [j + 1, j + 3, j + 5]] = np.eye(3)
                D[k, end, 3:, j + 4] = np.array([-tr, -tx, 0.0]) / r
                D[k, end, 5, j + 2] = 1.0 / r
                A[k, end, 3:, j : j + 6 : 2] = (
                    np.array([[tx, tr, 0.0], [-tr, tx, 0.0], [0.0, 0.0, 1.0]]) / r
                )
        return cls(elements, D, A)

    def axis(self, raw):
        return AxisMap(self, raw)

    def harmonic(self, raw, phi, projection=None):
        return HarmonicMap(self, raw, phi, projection)


class AxisMap:
    """Actual nodal slopes, including the first and second variations of the constraint."""

    def __init__(self, joints, raw):
        self.j = joints
        y = np.einsum("jkai,...ji->...jka", joints.D, raw[..., joints.elements, :])
        f, self.grad, self.H = _slope(y)
        self.local = raw.copy()
        self.local[..., joints.elements[:, None], _SLOTS] += f

    def _first(self, angular):
        D = self.j.A if angular else self.j.D
        P = np.zeros((*self.grad.shape[:-2], 12, 12), dtype=self.grad.dtype)
        if not angular:
            P += np.eye(12)
        P[..., _SLOTS, :] += np.einsum("...jka,jkai->...jki", self.grad, D)
        return P

    def _second(self, forces, L, R):
        weights = forces[..., self.j.elements[:, None], _SLOTS]
        return (L.swapaxes(-2, -1) @ (self.H * weights[..., None, None]) @ R).sum(axis=-3)

    def pull(self, force, tangent):
        indices = self.j.elements
        P = self._first(False)
        adj = P.swapaxes(-2, -1)
        K = tangent.copy()
        K[..., indices, :, :] = adj @ tangent[..., indices, :, :] @ P + self._second(
            force, self.j.D, self.j.D
        )
        return self.adjoint(force, adj), K

    def adjoint(self, force, adj=None):
        if adj is None:
            adj = self._first(False).swapaxes(-2, -1)
        indices = self.j.elements
        F = force.copy()
        F[..., indices, :] = np.einsum("...jik,...jk->...ji", adj, force[..., indices, :])
        return F

    def mode(self, local, n):
        i = self.j.elements
        corrected = local.astype(complex)
        corrected[i] = np.einsum(
            "eij,ej->ei", self._first(False) + 1j * n * self._first(True), local[i]
        )
        return corrected

    def polynomial(self, coefficients, force):
        """Form P(n)* K(n) P(n) + f . q''(n) for a general perturbation.

        Work in powers of i n for the convolution. In the absence of
        azimuthal slip the first variation has degree zero and the
        original quartic band suffices. Twist can require degree six.
        """
        idx = self.j.elements
        P = self._first(False)
        Q = self._first(True)
        adj = P.swapaxes(-2, -1)
        B = Q.swapaxes(-2, -1)
        C = coefficients[..., idx, :, :, :].copy()
        C[..., 2:4, :, :] *= -1
        extra = 2 if np.any(Q) else 0
        new = np.zeros((*C.shape[:-3], 5 + extra, 12, 12))
        new[..., :5, :, :] = adj[..., None, :, :] @ C @ P[..., None, :, :]
        if extra:
            mixed = adj[..., None, :, :] @ C @ Q[..., None, :, :]
            new[..., 1:6, :, :] += mixed - B[..., None, :, :] @ C @ P[..., None, :, :]
            new[..., 2:7, :, :] -= B[..., None, :, :] @ C @ Q[..., None, :, :]
        D, A = self.j.D, self.j.A
        new[..., 0, :, :] += self._second(force, D, D)
        interaction = self._second(force, D, A)
        new[..., 1, :, :] += interaction - interaction.swapaxes(-2, -1)
        new[..., 2, :, :] -= self._second(force, A, A)
        new[..., 2:4, :, :] *= -1
        if extra:
            new[..., 6, :, :] *= -1
            result = np.zeros((*coefficients.shape[:-3], 7, 12, 12))
            result[..., :5, :, :] = coefficients
        else:
            result = coefficients.copy()
        result[..., idx, :, :, :] = new
        return result


class HarmonicMap:
    """Enforce the tangent plane in the retained real Fourier space.

    The projected normal slopes are differentiated before assembling
    the residual and Hessian. A stability check on a wider space uses
    that wider projection and reports its equilibrium error.
    """

    def __init__(self, joints, raw, phi, projection=None):
        self.j = joints
        self.value = phi[:, 0]
        self.derivative = phi[:, 1]
        self.w = phi.shape[-1]
        self.projection = self.value * (2.0 / len(phi))
        self.projection[:, 0] *= 0.5
        if projection is not None:
            self.projection = projection
        f, self.grad, self.H = _slope(self._coordinates(raw))
        physical = raw.reshape(-1, 12, self.w).copy()
        physical[joints.elements[:, None], _SLOTS] += f @ self.projection
        self.local = physical.reshape(raw.shape)

    def family(self, basis, force, quadrature=None):
        """Restrict the tangent map to one real cyclic family on this sector.

        basis already includes the root-mean-square weights of the phase
        pair. The force multiplying the second variation is periodic and
        uses the original sector projection, independent of trial phase.
        """
        result = copy(self)
        copies, points = basis.shape[:2]
        phi = basis.reshape(copies * points, 3, -1)
        result.value = phi[:, 0]
        result.derivative = phi[:, 1]
        result.w = phi.shape[-1]
        result.projection = result.value * (2.0 / points)
        if quadrature is not None:
            result.projection = result.value * (2 * np.tile(quadrature, copies))[:, None]
        result.grad = np.tile(self.grad, (1, 1, copies, 1))
        result.H = np.tile(self.H, (1, 1, copies, 1, 1))
        weights = np.tile(self._weights(force), (1, 1, copies))
        return result, weights

    def _coordinates(self, v):
        q = v.reshape(-1, 12, self.w)[self.j.elements]
        return np.einsum("jkbi,jia->jkab", self.j.D, q @ self.value.T) + np.einsum(
            "jkbi,jia->jkab", self.j.A, q @ self.derivative.T
        )

    def _weights(self, f):
        return f.reshape(-1, 12, self.w)[self.j.elements[:, None], _SLOTS] @ self.projection.T

    def direct(self, v):
        # Project the derivative of the compatibility condition.
        variation = self._coordinates(v)
        correction = np.sum(self.grad * variation, axis=-1)
        out = v.reshape(-1, 12, self.w).copy()
        out[self.j.elements[:, None], _SLOTS] += correction @ self.projection
        return out.reshape(v.shape)

    def adjoint(self, force, *, base_force=None, direction=None, base_weights=None):
        # Include the force times the second derivative for a tangent action.
        g = self._weights(force)[..., None] * self.grad
        if direction is not None:
            h = self.H @ self._coordinates(direction)[..., None]
            if base_weights is None:
                base_weights = self._weights(base_force)
            g += base_weights[..., None] * h[..., 0]
        out = force.reshape(-1, 12, self.w).copy()
        out[self.j.elements] += (
            np.einsum("jkab,jkbi->jia", g, self.j.D) @ self.value
            + np.einsum("jkab,jkbi->jia", g, self.j.A) @ self.derivative
        )
        return out.reshape(force.shape)

    def pull(self, force, tangent):
        # Dense transforms are local to the few incident elements in
        # equilibrium. The matrix-free stability path uses direct/adjoint.
        size = self.w * 12
        idx = self.j.elements
        T = (
            np.einsum("jkbi,aw->jkabiw", self.j.D, self.value)
            + np.einsum("jkbi,aw->jkabiw", self.j.A, self.derivative)
        ).reshape(*self.grad.shape, size)
        change = np.einsum("jkab,jkabi->jkai", self.grad, T)
        P = np.broadcast_to(np.eye(size), (len(idx), size, size)).copy()
        slots = (_SLOTS[:, None] * self.w + np.arange(self.w)).ravel()
        P[:, slots, :] += (self.projection.T @ change).reshape(len(idx), -1, size)
        Hess = self.H * self._weights(force)[..., None, None]
        flat = T.reshape(len(idx), -1, size)
        G = flat.swapaxes(-2, -1) @ (Hess @ T).reshape(flat.shape)
        K = tangent.copy()
        K[idx] = P.swapaxes(-2, -1) @ tangent[idx] @ P + G
        return self.adjoint(force), K
