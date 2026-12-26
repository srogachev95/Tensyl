"""Test a proposed first load in a rebalanced, wider cylinder space."""

from dataclasses import dataclass

import numpy as np

from tensyl.shells.analysis.cluster import _prepared
from tensyl.shells.analysis.prestress import _bands, _folded, _parities
from tensyl.shells.solve.spectrum import lower_factor, upper_witness
from tensyl.shells.system import families


@dataclass(frozen=True, slots=True)
class Window:
    """All lower shifts and one upper witness are required for acceptance."""

    lower: float
    upper: float
    phases: tuple[int, ...]
    witness: float | None
    corrections: int
    reason: str
    failed_phase: int | None = None

    @property
    def passed(self):
        return self.reason == "bounded"


def _project(candidate, state, space, pair):
    # The transferred direction need only be admissible. In particular
    # interpolation error may destroy its usefulness, never the bound.
    phi = candidate._space.at(space.theta)[:, 0]
    q = candidate._amplitude @ (phi.T @ space.project)
    if pair is not None:
        q[~pair.free] = 0
        reduced = np.empty(pair.retained.shape)
        for i in range(6):
            reduced[i::6] = q[i::6] @ pair.columns[i // 4]
        return reduced[pair.retained]
    fixed, _ = families.constraints(
        state.model.base, state.case, space, omit_constant=bool(space.phase)
    )
    return np.delete(q.ravel(), fixed)


def check_window(state, orders, candidate, *, tolerance=0.001, equilibrium_tolerance=1e-5):
    """Screen a first load after a fresh preload on the same meridian.

    The trial mode supplies an upper witness only. Even an exact eigenvector
    can miss a lower mode in a different phase. Test positive definiteness
    at the lower edge in every phase, independently of that vector.
    """
    if not (
        0 < tolerance < 1
        and candidate.factor_interval is not None
        and 0 < candidate.factor_interval[0] < candidate.factor < np.inf
        and candidate.increment == state.case
        and 0 <= candidate.residual <= 1e-7
        and state.model.coupled
        and candidate._mesh is state.model.base._mesh
        and candidate._space is not None
        and candidate.families
    ):
        raise ValueError("Use a bounded candidate on the same meridian and a relative tolerance.")
    first = candidate.factor
    lower, upper = first / (1 + tolerance), first / (1 - tolerance)
    if not 0 < lower < first < upper < np.inf:
        raise ValueError("Use a finite, resolvable load window.")
    phase = min(candidate.families, key=lambda f: f.value).phase
    tested = []
    witness, corrections = None, 0
    zero, spaces, axis = _prepared(state, orders, equilibrium_tolerance)
    terms = _folded(zero, axis)
    for space in spaces:
        for block in _parities(state, zero, space, axis, terms):
            G, K, ties, pair = _bands(state, zero, space, axis, pair=block, terms=terms)
            if ties:
                raise ValueError("Use a sharp strip on a cylinder with two open cuts.")
            factor = lower_factor(G, K, lower)
            if factor is None:
                return Window(
                    lower,
                    upper,
                    tuple(tested),
                    witness,
                    corrections,
                    "lower_unresolved",
                    space.phase,
                )
            if space.phase == phase and witness is None:
                v = _project(candidate, state, space, pair)
                witness, steps = upper_witness(G, K, factor, v, upper)
                corrections += steps
            del G, K, factor
        tested.append(space.phase)
    reason = "bounded" if witness is not None and lower < witness <= upper else "upper_unresolved"
    return Window(lower, upper, tuple(tested), witness, corrections, reason)
