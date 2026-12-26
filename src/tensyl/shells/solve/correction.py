"""Elastic work gained by adding a candidate group to a retained space."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_factor, cho_solve


@dataclass(frozen=True, slots=True)
class Gain:
    work: np.ndarray
    retained: np.ndarray
    added: np.ndarray


def incremental(A, B, D, r0, r1):
    """Rebalance the retained coordinates before measuring the added work.

    Columns are independent right hand sides. Both factors must be
    positive. The estimator ranks candidates and cannot bound a load.
    """
    if any(np.ndim(a) != 2 for a in (A, B, D, r0, r1)) or r0.shape[1] != r1.shape[1]:
        raise ValueError("Use matrix blocks and matching columns of residuals.")
    try:
        factor = cho_factor(A, lower=True)
        coupling = cho_solve(factor, B)
        initial = cho_solve(factor, r0)
        S = D - B.T @ coupling
        d = r1 - B.T @ initial
        added = cho_solve(cho_factor((S + S.T) / 2, lower=True), d)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("The enlarged elastic metric must be positive definite.") from exc
    work = np.sum(d * added, axis=0)
    if not np.all(np.isfinite(work) & (work >= 0)):
        raise ArithmeticError("Unresolved incremental elastic work.")
    return Gain(work, initial - coupling @ added, added)
