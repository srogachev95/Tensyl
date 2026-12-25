"""Correct a predictor in a fixed hyperplane, including at a simple fold."""

import numpy as np
from scipy.sparse import bmat, csc_matrix, diags
from scipy.sparse.linalg import splu

from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.system._band import solve
from tensyl.shells.system._fourier import positive
from tensyl.shells.system._spans import full_solve


def correct(predicted, row, evaluate, max_iterations, *, radius=None):
    """Solve the augmented equations with the predictor plane held fixed.

    evaluate returns either a verified point or a bordered correction.
    Secant and tangent predictors have different acceptance tests.
    """
    x = predicted.copy()
    for iteration in range(max_iterations):
        plane = float(row @ (predicted - x))
        point, delta = evaluate(x, plane, iteration)
        if point is not None:
            return point
        x += delta
        if radius is not None and not radius(x - predicted):
            raise ConvergenceError("Correction exceeded half a predictor step.")
    raise ConvergenceError("Continuation correction did not converge.")


def _sparse_border(K, column, row, rhs):
    """Pivot the whole border if the structural block is singular at a fold."""
    diagonals = range(1 - len(K), len(K))
    A = diags([K[abs(i)] for i in diagonals], diagonals, shape=(len(column),) * 2, format="csc")
    return sparse_border(A, column, row, rhs, natural=True)


def sparse_border(A, column, row, rhs, *, natural=False):
    matrix = bmat(
        [
            [A, csc_matrix(column[:, None])],
            [csc_matrix(row[None, :-1]), csc_matrix(row[-1:].reshape(1, 1))],
        ],
        format="csc",
    )
    if not natural:
        return full_solve(matrix, rhs)
    # Natural ordering keeps the two dense borders last in an otherwise
    # narrow meridian matrix. Sparse LU can pivot the force equations.
    try:
        return splu(matrix, permc_spec="NATURAL").solve(rhs)
    except RuntimeError as exc:
        raise ConvergenceError(
            "Singular continuation equations. Check for a branch point."
        ) from exc


def border(K, column, row, force, plane):
    """Solve the augmented equilibrium using one band factor and two right sides."""
    try:
        both, pd = solve(K, np.column_stack((force, column)))
        u, v = both.T
        denominator = row[-1] - row[:-1] @ v
        if denominator != 0 and np.all(np.isfinite(both)):
            rate = (plane - row[:-1] @ u) / denominator
            dq = u - rate * v
            # At a simple fold the two large particular solutions can
            # cancel. Switch to a pivoted border before losing accuracy.
            size = max(np.linalg.norm(u), abs(rate) * np.linalg.norm(v))
            if np.all(np.isfinite(dq)) and size <= 1e5 * max(
                np.linalg.norm(dq), np.finfo(float).tiny
            ):
                return np.r_[dq, rate], pd
    except np.linalg.LinAlgError:
        pass
    return _sparse_border(K, column, row, np.r_[force, plane]), positive(K)
