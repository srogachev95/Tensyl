"""Rayleigh–Ritz screening of multiple load directions on one periodic cell."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import eigh

from tensyl.core.typing import FloatArray
from tensyl.periodic.phases import LocalBuckling
from tensyl.periodic.stability import LocalStability, geometric
from tensyl.walls.state import SectionState


@dataclass(frozen=True, slots=True, eq=False)
class LocalAudit:
    """Direct reanalysis, excess of the estimate and omitted force at the Ritz mode."""

    direct: LocalBuckling
    estimate: float
    phase: tuple[float, float] | None
    residual: float | None

    @property
    def relative_excess(self) -> float | None:
        """Estimated factor divided by the full-space value minus one."""
        if not np.isfinite(self.direct.factor):
            return None
        return self.estimate / self.direct.factor - 1.0


@dataclass(frozen=True, slots=True, eq=False)
class LocalScreen:
    """Ritz estimates with original case axes. Use audit to recheck an individual row."""

    factors: FloatArray
    phase_indices: np.ndarray
    states: SectionState = field(repr=False)
    search: RitzSearch = field(repr=False)

    def audit(self, index=()) -> LocalAudit:
        """Recheck every phase on the full cell, plus the winning Ritz vector's residual."""
        inc = self.states[index]
        if inc.shape:
            raise ValueError("Choose a single state for a direct audit.")
        local = self.search.direct
        result = local.solve(inc)
        i = int(self.phase_indices[index])
        estimate = float(self.factors[index])
        if i < 0:
            return LocalAudit(result, estimate, None, None)
        phase = (float(local.phases[i, 0]), float(local.phases[i, 1]))
        op = local._phase(phase)
        block = self.search._blocks[i]
        eta = inc._mechanical()
        H = np.einsum("a,aij->ij", eta, block.bank)
        _, vectors = np.linalg.eigh(H)
        v = block.V @ vectors[:, -1]
        Av = op.A @ v
        G = geometric(local._cell, eta)
        imbalance = Av + estimate * (op.ZH @ (G @ (op.Z @ v)))
        residual = float(np.linalg.norm(imbalance) / np.linalg.norm(Av))
        return LocalAudit(result, estimate, phase, residual)


@dataclass(frozen=True, slots=True, eq=False)
class _Block:
    V: np.ndarray
    bank: np.ndarray

    def largest(self, states):
        n = self.bank.shape[-1]
        H = states @ self.bank.reshape(len(self.bank), -1)
        return np.linalg.eigvalsh(H.reshape(-1, n, n))[:, -1]


@dataclass(frozen=True, slots=True, eq=False)
class RitzSearch:
    """A fixed set of phase-specific mode subspaces, orthonormal in preload energy."""

    direct: LocalStability
    _blocks: tuple[_Block, ...] = field(repr=False)

    @property
    def ranks(self) -> tuple[int, ...]:
        """Retained modes per phase after removing dependent snapshots."""
        return tuple(b.V.shape[1] for b in self._blocks)

    def screen(self, increments: SectionState, *, chunk_size: int = 256) -> LocalScreen:
        """Return positive Ritz factors over the same phase samples as the direct search.

        All state axes are independent rows. For a fixed stable preload a
        subspace can miss a lower mode. No positive Ritz crossing gives
        infinity and phase index -1. Verify important rows with audit().
        """
        if (
            not isinstance(increments, SectionState)
            or increments.section is not self.direct.section
        ):
            raise ValueError("Use states from the section that supplied the Ritz basis.")
        if type(chunk_size) is not int or chunk_size < 1:
            raise ValueError("chunk_size must be a positive integer.")
        eta = increments._mechanical()
        states = eta.reshape(-1, eta.shape[-1])
        best = np.zeros(len(states))
        indices = np.full(len(states), -1, dtype=int)
        for start in range(0, len(states), chunk_size):
            rows = slice(start, start + chunk_size)
            for j, block in enumerate(self._blocks):
                roots = block.largest(states[rows])
                if not np.isfinite(roots).all():
                    raise ArithmeticError("Non-finite projected local eigenvalue.")
                take = roots > best[rows]
                indices[rows][take] = j
                best[rows][take] = roots[take]
        factors = np.divide(1.0, best, out=np.full_like(best, np.inf), where=best > 0.0)
        factors.setflags(write=False)
        indices.setflags(write=False)
        return LocalScreen(
            factors.reshape(increments.shape), indices.reshape(increments.shape), increments, self
        )


def _block(op, loads, operators, modes):
    # Use the same preload metric as the original generalized problem.
    S = np.hstack([op.spectrum(G, modes)[1] for G in loads])
    gram = S.conj().T @ (op.A @ S)
    values, U = eigh((gram + gram.conj().T) * 0.5)
    # Keep independent directions, avoiding amplification of roundoff in
    # nearly repeated modes. Check the resulting metric explicitly.
    keep = values > values[-1] * 1e-8
    if not np.any(keep):
        raise ArithmeticError("Empty Ritz basis.")
    V = S @ (U[:, keep] / np.sqrt(values[keep]))
    metric = V.conj().T @ (op.A @ V)
    if not np.allclose(metric, np.eye(V.shape[1]), rtol=0.0, atol=1e-6):
        raise ArithmeticError("Ill-conditioned Ritz basis. Check training directions.")
    # A final orthogonalization removes roundoff amplified by repeated
    # training directions. Form all geometric stiffness projections once.
    L = np.linalg.cholesky((metric + metric.conj().T) * 0.5)
    V = np.linalg.solve(L, V.conj().T).conj().T
    physical = op.Z @ V
    H = np.stack([-physical.conj().T @ (g @ physical) for g in operators])
    bank = 0.5 * (H + H.conj().transpose(0, 2, 1))
    bank.setflags(write=False)
    V.setflags(write=False)
    return _Block(V, bank)


def build(local: LocalStability, training: SectionState | None, modes: int) -> RitzSearch:
    if type(modes) is not int or modes < 1:
        raise ValueError("Use a positive integer number of modes per training direction.")
    if training is None:
        training = local.section.solve(
            membrane_force=[[-1, 0, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1], [-1, -1, 0]],
            curvature=[0, 0, 0],
        )
    if not isinstance(training, SectionState) or training.section is not local.section:
        raise ValueError("Use training states from the prepared section.")
    eta = training._mechanical()
    states = eta.reshape(-1, eta.shape[-1])
    if not len(states) or np.any(~np.any(states, axis=1)):
        raise ValueError("Supply nonzero training directions.")
    operators = [geometric(local._cell, e) for e in np.eye(eta.shape[-1])]
    loads = [geometric(local._cell, row) for row in states]
    blocks = tuple(
        _block(local._phase((float(x), float(y))), loads, operators, modes) for x, y in local.phases
    )
    return RitzSearch(local, blocks)
