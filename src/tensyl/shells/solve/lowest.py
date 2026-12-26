"""Lowest eigenpair of a real, symmetric band pencil with a positive metric.

Cholesky of A - s B gives a lower bound independently of the starting
vector. Lanczos alone can stay in a higher invariant subspace. See the
shift-and-invert construction in the ARPACK Users' Guide, chapter 2.
"""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_solve_banded, cholesky_banded, get_blas_funcs
from scipy.sparse.linalg import ArpackError, ArpackNoConvergence, LinearOperator, eigsh

from tensyl.core.compiled import jit

dsbmv, dtbmv, dtbsv = get_blas_funcs(("sbmv", "tbmv", "tbsv"), dtype=float)


@dataclass(frozen=True, slots=True)
class Lowest:
    value: float
    vector: np.ndarray
    residual: float
    bound: float
    factorizations: int
    products: int


def _product(band, v):
    return dsbmv(len(band) - 1, 1.0, band, v, lower=1)


@jit
def _compensated(band, v):
    """Sum a symmetric band row with Neumaier compensation in the original units."""
    width, n = band.shape
    result = np.empty(n)
    for i in range(n):
        total = correction = 0.0
        for j in range(max(0, i + 1 - width), min(i + width, n)):
            term = band[abs(i - j), min(i, j)] * v[j]
            updated = total + term
            if abs(total) >= abs(term):
                correction += (total - updated) + term
            else:
                correction += (term - updated) + total
            total = updated
        result[i] = total + correction
    return result


def _factor(A, B, s):
    work = np.empty(A.shape, dtype=float, order="F")
    np.multiply(B, -s, out=work)
    np.add(work, A, out=work)
    return cholesky_banded(work, lower=True, check_finite=False, overwrite_ab=True)


def _coupling_scale(A, B):
    """Largest off-diagonal stiffness with each coordinate scaled to unit B work."""
    weights = np.sqrt(B[0])
    scale = 0.0
    for d in range(1, min(len(A), len(weights))):
        values = A[d, :-d] / (weights[:-d] * weights[d:])
        scale = max(scale, float(np.max(abs(values))))
    return scale


def _below(A, B, s, step):
    for attempt in range(1, 65):
        try:
            return s, _factor(A, B, s), attempt
        except np.linalg.LinAlgError:
            if attempt == 8:
                # Tiny diagonal quotients can hide a large negative
                # mode. Scan the couplings only if doubling has stalled.
                step = max(step, np.sqrt(np.finfo(float).eps) * _coupling_scale(A, B))
            s -= step
            step *= 2
            if not np.isfinite(s):
                break
    raise ArithmeticError("Could not bracket the lowest mode with a positive factor.")


class _Shifted(LinearOperator):
    """The largest eigenvalue of L⁻¹ B L⁻ᵀ is 1 / (theta - s)."""

    def __init__(self, L, B):
        super().__init__(np.dtype(float), (L.shape[1],) * 2)
        self.L, self.B = L, B
        self.products = 0

    def _matvec(self, x):
        self.products += 1
        d = len(self.L) - 1
        right = dtbsv(d, self.L, x, lower=1, trans=1)
        return dtbsv(d, self.L, _product(self.B, right), lower=1, overwrite_x=1)


def _largest(op, v, tolerance, max_iterations):
    # Near the unloaded state many modes have nearly equal work.
    # Allow a wider restart space before declaring the search unresolved.
    # Small systems can afford an unrestarted solve (at most 4.5 MiB).
    n = len(v)
    wide = min(n, 72, max(12, (64 * 1024**2) // v.nbytes))
    sizes = [min(12, n), wide]
    if n <= 768:
        sizes.append(n)
    for size in dict.fromkeys(sizes):
        try:
            _, vectors = eigsh(
                op, k=1, which="LA", ncv=size, v0=v, tol=tolerance * 0.1, maxiter=max_iterations
            )
            return vectors[:, 0]
        except ArpackNoConvergence:
            if size == sizes[-1]:
                raise


def _estimate(L, A):
    """Suggest a shift by projecting L⁻¹ A L⁻ᵀ onto a short Lanczos sequence."""
    op = _Shifted(L, A)
    x = np.random.default_rng(37).standard_normal(L.shape[1])
    v = x / np.linalg.norm(x)
    previous = np.zeros_like(v)
    size = min(len(v), 12)
    T = np.zeros((size, size))
    for i in range(size):
        y = op.matvec(v) - previous
        T[i, i] = v @ y
        y -= T[i, i] * v
        beta = np.linalg.norm(y)
        if beta == 0 or i + 1 == size:
            break
        T[i, i + 1] = T[i + 1, i] = beta
        previous, v = beta * v, y / beta
    # This is only a starting guess. A missed mode must still fail the
    # shifted Cholesky test, even for an exactly invariant starting space.
    value = np.linalg.eigvalsh(T[: op.products, : op.products])[0]
    return min(0.0, 1.02 * value), op.products


def _lanczos(L, B, start, tolerance, max_iterations):
    n = L.shape[1]
    d = len(L) - 1
    op = _Shifted(L, B)
    v = np.random.default_rng(1343).standard_normal(n)
    if start is not None and np.any(start):
        v = dtbmv(d, L, np.asarray(start, float), lower=1, trans=1)
    if n == 1:
        return np.ones(1), 0
    try:
        vector = _largest(op, v, tolerance, max_iterations)
    except ArpackError as exc:
        raise ArithmeticError("The shifted band search did not converge.") from exc
    return dtbsv(d, L, vector, lower=1, trans=1), op.products


def _check(A, B, v, reference, product=_product):
    av, bv = product(A, v), product(B, v)
    norm = float(v @ bv)
    if not (norm > 0 and np.isfinite(norm)):
        raise ArithmeticError("The reference mode has no positive energy.")
    value = float(v @ av / norm)
    error = float(np.linalg.norm(av - value * bv))
    # At a loss point both actions can vanish. A Rayleigh quotient of a
    # coordinate vector gives a nonzero comparison scale in the same units.
    metric = float(np.linalg.norm(bv))
    scale = max(float(np.linalg.norm(av)), abs(value) * metric, reference * metric)
    return value, v / np.sqrt(norm), error / scale, error / metric


def _correct(A, B, L, v, value, scale):
    """Correct one residual with the existing positive shifted factor.

    Stiff rows on a fine mesh can cancel down to the residual scale.
    Recompute both actions before and after the correction. The new
    quotient still needs its own independent lower shift.
    """
    residual = _compensated(A, v) - value * _compensated(B, v)
    step = cho_solve_banded((L, True), residual, check_finite=True)
    return _check(A, B, v - step, scale, _compensated)


def lowest(A, B, *, below, start=None, tolerance=1e-9, max_iterations=None, probe=False) -> Lowest:
    """Bound the minimum of A v = theta B v in lower-band storage.

    B must be positive on the free coordinates. A previous solution can
    suggest a shift and a starting mode, but neither restricts the search.
    The bound applies to this discrete pencil, at working precision.
    """
    A, B = np.asfortranarray(A, float), np.asfortranarray(B, float)
    if A.shape != B.shape or A.ndim != 2 or min(A.shape) < 1:
        raise ValueError("Use two nonempty lower bands of the same shape.")
    if not (np.isfinite(A).all() and np.isfinite(B).all() and np.isfinite(below)):
        raise ArithmeticError("Nonfinite band pencil or shift.")
    try:
        reference = cholesky_banded(B, lower=True, check_finite=False)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("The reference stiffness must be positive definite.") from exc
    scale = float(np.max(abs(A[0] / B[0]))) or 1.0
    s = float(below)
    products = 0
    if probe and not s:
        s, products = _estimate(reference, A)
    del reference
    step = abs(s) * 0.02 if s else scale
    # A nearby shift or a failed certificate can be arbitrarily close
    # to zero. Leave enough room in the doubling search to reach the
    # scale of the pencil without widening the certificate itself.
    minimum_step = np.sqrt(np.finfo(float).eps) * scale
    factors = 1
    for _ in range(5):
        s, L, cost = _below(A, B, s, max(step, minimum_step))
        factors += cost
        v, count = _lanczos(L, B, start, tolerance, max_iterations)
        products += count + 2
        value, v, residual, error = _check(A, B, v, scale)
        if residual > tolerance:
            value, v, residual, error = _correct(A, B, L, v, value, scale)
            products += 4
        del L
        if not np.isfinite(residual):
            raise ArithmeticError("Nonfinite residual on the original band pencil.")
        gap = max(10 * error, 1e-7 * abs(value), np.finfo(float).eps * scale)
        bound = value - gap
        factors += 1
        try:
            _factor(A, B, bound)
        except np.linalg.LinAlgError:
            # A missed lower mode makes this test fail even at zero residual.
            start = None
            s = bound
            step = gap
            continue
        if residual <= tolerance:
            return Lowest(value, v, residual, bound, factors, products)
        # A closer shift can resolve a cluster that limited the first solve.
        s = bound
        start = v
        step = gap
    raise ArithmeticError("Could not certify the lowest mode in five searches.")
