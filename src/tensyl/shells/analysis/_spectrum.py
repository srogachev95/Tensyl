"""Constrained stability operators for a loaded graph of Fourier shells.

See theory/branched-shells.md. All branch actions and stiffnesses use the
same virtual motions as the equilibrium solve, including follower forces.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from scipy import linalg
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, splu

from tensyl.shells.element import _kernel
from tensyl.shells.results.evidence import Status
from tensyl.shells.results.resolution import DEFAULT_THRESHOLDS, mode_resolution
from tensyl.shells.system._spans import Partition, scatter, symmetric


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
    relative: dict
    clustered: bool
    space: Any = None

    def slip(self, end, *, theta=0.0):
        """Relative translations and rotation on a branch, normalized to the mode peak."""
        phase = _phases(self.orders, theta, self.space)
        return (phase @ self.relative[end].T).real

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


def static_candidates(start, end):
    """Check the tangent chord for repeated roots invisible to determinant parity.

    A real root of the *interpolated* pencil only identifies an interval to
    resample. Both null spaces must also survive the actual equilibrium solve.
    Scale the pair together so a change of units cannot move a candidate.
    """
    if start.shape != end.shape:
        raise ValueError("Use the same constrained space on both sides.")
    rows = np.maximum(
        abs(start).max(axis=1).toarray().ravel(), abs(end).max(axis=1).toarray().ravel()
    )
    s = diags(1 / np.sqrt(np.maximum(rows, 1e-30)))
    a, b = ((s @ k @ s).toarray() for k in (start, end))
    roots = linalg.eigvals(a, a - b)
    result = []
    for root in sorted(roots, key=lambda z: z.real):
        if not np.isfinite(root) or abs(root.imag) > 1e-9 or not 0 < root.real < 1:
            continue
        t = float(root.real)
        if result and t - result[-1]["fraction"] < 1e-9:
            continue
        h = (1 - t) * a + t * b
        left, values, right = linalg.svd(h)
        count = int(np.sum(values <= 1e-9 * max(1.0, values[0])))
        if not count:
            continue
        result.append(
            dict(
                fraction=t,
                dimension=count,
                left=float(np.linalg.norm(left[:, -count:].conj().T @ h)),
                right=float(np.linalg.norm(h @ right[-count:].conj().T)),
            )
        )
    return result


def _phases(orders, theta, space):
    if space is None or not space.knots:
        return np.exp(1j * np.asarray(theta)[..., None] * np.asarray(orders))
    f = space.at(theta)[..., 0, :]
    return np.concatenate([f[..., :1], f[..., 1::2] + 1j * f[..., 2::2]], axis=-1)


def _peaks(mesh, orders, v, space):
    # Search both element ends and Gauss stations. Include the pole.
    x = np.einsum("eqij,ejn->eqin", mesh.shape[:, :, 0], v[mesh.indices])
    ends = v[mesh.indices.reshape(-1, 2, 6)[:, :, ::2]]
    x = np.concatenate([ends[:, :1], x, ends[:, 1:]], axis=1)
    angles = np.arange(max(1, 8 * max(orders))) * 2 * np.pi / max(1, 8 * max(orders))
    if space and space.knots:
        angles = np.r_[angles, space.theta, space.knots]
    phases = _phases(orders, angles, space).T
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
    return v / scale, scale, {k: (m / scale, u, t) for k, (m, u, t) in peaks.items()}


@dataclass
class Block:
    K: Any
    partition: Any
    T: Any
    J: Any
    orders: tuple
    mesh: Any
    coordinates: Any
    space: Any = None

    def positive(self):
        if symmetric(self.K):
            return self.partition.positive(self.K)
        return _orientation(self.K)

    def mode(self, before=None, *, pencil=None, vector=None):
        A = self.K if pencil is None else pencil
        s, H = _scale(A)
        conservative = symmetric(A)
        clustered = False
        if vector is not None:
            y = x = vector / s
        elif conservative:
            count = min(2, H.shape[0])
            if H.shape[0] <= 420:
                values, v = linalg.eigh(H.toarray(), subset_by_index=(0, count - 1))
            else:
                values, v = eigsh(H, k=count, sigma=0.0, which="LM", tol=1e-11)
                sort = np.argsort(values.real)
                values, v = values[sort], v[:, sort]
            clustered = count > 1 and values[1] <= max(abs(values[0]) * 2, 1e-12)
            y = x = v[:, 0]
        else:
            u, singular, vh = linalg.svd(H.toarray(), full_matrices=False)
            clustered = len(singular) > 1 and singular[-2] <= max(singular[-1] * 2, 1.0e-12)
            y, x = u[:, -1], vh[-1].conj()
        r = float(np.linalg.norm(H @ x) / np.linalg.norm(x))
        left_error = float(np.linalg.norm(H.getH() @ y) / np.linalg.norm(y))
        right = s * x
        left = s * y
        v = self.J @ (self.T @ right)
        if len(self.orders) > 1:
            v = v.reshape(-1, self.space.width if self.space else 1)
            v = np.column_stack([v[:, 0], v[:, 1::2] - 1j * v[:, 2::2]])
        else:
            v = v[:, None]
        amp, scale, peaks = _peaks(self.mesh, self.orders, v, self.space)
        motion = (self.T @ right).reshape(-1, self.space.width if self.space else 1) / scale
        motion = np.column_stack([motion[:, 0], motion[:, 1::2] - 1j * motion[:, 2::2]])
        relative = {
            end: motion[ids[4:8]]
            for (_, end), ids in zip(self.coordinates.names, self.coordinates.rows, strict=True)
        }
        parts = mode_resolution(self.mesh, self.orders, amp, DEFAULT_THRESHOLDS, space=self.space)
        work = None
        if before is not None:
            work = (
                float(np.vdot(left, before.K @ right).real),
                float(np.vdot(left, A @ right).real),
            )
        return StageMode(
            self.orders,
            amp,
            r,
            left_error,
            tuple(parts),
            peaks,
            work,
            left,
            right,
            relative,
            bool(clustered),
            self.space,
        )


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
        if n == 1:
            c.check_tilt(self.planar, state.loads)
        if n:
            if model.width != 1 or model.patterned:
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
            T, partition = c.restriction(model.space.constraints, self.planar)
            if e.work.updates:
                partition = Partition((np.arange(T.shape[1]),), np.array([], int))
        return Block(
            (T.getH() @ K @ T).tocsc(), partition, T, J, orders, m, c, None if n else model.space
        )


@dataclass(frozen=True, slots=True)
class StageStability:
    """Static tangent screen. None denotes an unsymmetric follower load.

    Each block lists its full set of orders. A coupled loss cannot be
    attributed to a single wave. The check concerns the sampled state,
    without any assertion about the preceding load path.
    """

    orders: tuple[int, ...]
    blocks: tuple[tuple[int, ...], ...]
    positive: tuple[bool | None, ...]
    residual: float
    convergence: Any = None

    @property
    def positive_definite(self):
        return None if None in self.positive else all(self.positive)


def screen(state, orders, accuracy):
    """Check independent modes or the complete coupled tangent at fixed loads."""
    from tensyl.shells.analysis.accuracy import limits
    from tensyl.shells.system._fourier import orders_tuple

    if state.geometry != "nonlinear":
        raise ValueError("Check stability at a nonlinear equilibrium.")
    model = state.model
    coupled = model.width != 1 or model.patterned
    if orders is None:
        from tensyl.shells.analysis._refinement import _cutoffs, _report, _row, _state_check

        report = state.convergence
        controls = limits(accuracy or (report.limits if report else None))
        from tensyl.shells.analysis._refinement import refine

        def evaluate(n, previous, index):
            trial = tuple(sorted(set(range(n + 1)) | set(model.orders)))
            sample = state
            if coupled and trial != model.orders:
                sample = model.fourier(trial).solve(state.case, loads=state.loads)
            result = screen(sample, trial, None)
            return sample, result, trial

        def compare(n, point, prior):
            sample, result, trial = point
            status = {True: "positive", False: "nonpositive", None: "unresolved_follower"}[
                result.positive_definite
            ]
            row = _row(trial, None, prior, status, False)
            row["equilibria"] = _state_check(sample, controls)
            return row

        (_, result, _), history = refine(_cutoffs(controls, coupled=coupled), evaluate, compare)
        proof = _report(history, controls)
        if report and not report.resolved:
            proof = replace(proof, status=Status.UNRESOLVED_EQUILIBRIUM)
        return replace(result, convergence=proof)
    elif accuracy is not None:
        raise ValueError("Choose automatic accuracy or explicit orders.")
    trial = tuple(sorted(set(orders_tuple(orders)) | {0}))
    if coupled:
        if len(trial) == 1 or not set(model.orders) <= set(trial):
            raise ValueError("Include all equilibrium orders and at least one positive order.")
        if trial != model.orders:
            state = model.fourier(trial).solve(state.case, loads=state.loads)
    spectrum = Spectrum(state)
    groups, positive = [], []
    for n in (0,) if coupled else trial:
        block = spectrum.block(n)
        groups.append(block.orders)
        positive.append(bool(block.positive()) if symmetric(block.K) else None)
    return StageStability(trial, tuple(groups), tuple(positive), state.residual)
