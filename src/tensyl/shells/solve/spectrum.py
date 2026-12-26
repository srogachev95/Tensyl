"""Count static crossings in a symmetric band pencil and extract the complete group."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_solve_banded, cholesky_banded
from scipy.sparse.linalg import ArpackError, eigsh

from .inertia import negative_count
from .lowest import _check, _factor, _product, _Shifted, dtbsv, lowest


@dataclass(frozen=True, slots=True)
class Spectrum:
    """The last vector is the first one found above the requested gap."""

    values: np.ndarray
    vectors: np.ndarray
    residuals: np.ndarray
    errors: np.ndarray
    bound: float


def lower_factor(G, K, lower):
    """Require positive elastic work. An uncertain lower shift supplies no bound."""
    try:
        elastic = cholesky_banded(K, lower=True, check_finite=True)
        threshold = 64 * len(K) * np.finfo(float).eps * K[0]
        if not np.all(elastic[0] ** 2 > threshold):
            raise ArithmeticError("Ambiguous unloaded stiffness in the wider space.")
        del elastic
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("Nonpositive unloaded stiffness in the wider space.") from exc
    work = np.empty_like(K, order="F")
    np.multiply(G, lower, out=work)
    work += K
    try:
        factor = cholesky_banded(work, lower=True, overwrite_ab=True, check_finite=True)
    except np.linalg.LinAlgError:
        factor = None
    if factor is None or not np.all(factor[0] ** 2 > threshold):
        return None
    return factor


def upper_witness(G, K, factor, v, upper):
    """Find negative work at the upper load, trying at most one inverse step."""
    for corrections in range(2):
        kv, gv = _product(K, v), _product(G, v)
        elastic, geometric = float(v @ kv), float(v @ gv)
        if not np.isfinite([elastic, geometric]).all() or elastic <= 0:
            break
        if geometric < 0 and elastic + upper * geometric < 0:
            # Require negative work beyond dot-product cancellation.
            magnitude = abs(v)
            work = magnitude @ (_product(abs(K), magnitude) + upper * _product(abs(G), magnitude))
            rounding = 4 * (len(v) + 2 * len(K)) * np.finfo(float).eps * work
            if elastic + upper * geometric < -rounding:
                return -elastic / geometric, corrections
        if not corrections:
            v = cho_solve_banded((factor, True), kv, check_finite=False)
    return None, corrections


def _count(G, K, factor):
    if not 0 < factor < np.inf:
        raise ValueError("Give a positive finite test load.")
    pencil = np.empty_like(K, order="F")
    np.multiply(G, factor, out=pencil)
    np.add(pencil, K, out=pencil)
    return negative_count(pencil, K[0])


def screen(G, K, factor):
    """Test a specified design load. A failed elastic factor never establishes loss."""
    if G.shape != K.shape or G.ndim != 2 or not np.isfinite(K).all():
        raise ValueError("Use matching bands and finite elastic stiffness.")
    try:
        cholesky_banded(K, lower=True, check_finite=False)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("The reference stiffness must be positive definite.") from exc
    return _count(G, K, factor)


def _extract(G, K, shift, count, tolerance, max_iterations):
    L = _factor(G, K, shift)
    op = _Shifted(L, K)
    try:
        _, z = eigsh(
            op,
            k=count,
            which="LA",
            v0=np.random.default_rng(917).normal(size=op.shape[0]),
            tol=tolerance * 0.01,
            maxiter=max_iterations,
        )
    except ArpackError as exc:
        raise ArithmeticError("The mode group did not converge.") from exc
    return [dtbsv(len(L) - 1, L, v, lower=1, trans=1) for v in z.T]


def _audit(G, K, vectors, tolerance):
    scale = float(np.max(abs(G[0] / K[0]))) or 1.0
    pairs = sorted((_check(G, K, v, scale) for v in vectors), key=lambda p: p[0])
    values = np.array([p[0] for p in pairs])
    basis = np.array([p[1] for p in pairs])
    residuals = np.array([p[2] for p in pairs])
    metric = np.array([_product(K, v) for v in basis])
    if not np.allclose(basis @ metric.T, np.eye(len(pairs)), rtol=0, atol=tolerance):
        raise ArithmeticError("Incomplete or dependent group in the elastic metric.")
    # In the original coordinates this norm is sqrt(r^T K^-1 r).
    # It bounds the distance to the nearest eigenvalue for unit K energy.
    L = cholesky_banded(K, lower=True, check_finite=False)
    errors = []
    for (value, v, _, _), kv in zip(pairs, metric, strict=True):
        r = _product(G, v) - value * kv
        errors.append(np.linalg.norm(dtbsv(len(L) - 1, L, r, lower=1)))
    errors = np.asarray(errors)
    if not (
        np.all(residuals <= tolerance)
        and np.all(errors <= tolerance * np.maximum(scale, abs(values)))
    ):
        raise ArithmeticError("Unresolved eigenpair in the original pencil.")
    return values, basis, residuals, errors


def through_gap(G, K, factor, *, limit=16, tolerance=1e-7, max_iterations=500):
    """Find every theta below -1/factor and one separated witness above it.

    The inertia count fixes the requested dimension independently of the
    Lanczos start. Check the leading value against a separate factor and
    reject groups whose residual intervals touch the shift.
    """
    if type(limit) is not int or limit < 1 or not 0 < tolerance < 1:
        raise ValueError("Check the cluster size limit and tolerance.")
    first = lowest(G, K, below=0, tolerance=min(1e-9, tolerance), max_iterations=max_iterations)
    count = _count(G, K, factor)
    if count > limit or count + 1 >= G.shape[1]:
        raise ArithmeticError("Extend the mode search beyond the cluster.")
    if count:
        shift = min(first.bound, first.value - abs(first.value) * 0.01)
        vectors = _extract(G, K, shift, count + 1, tolerance, max_iterations)
    else:
        vectors = [first.vector]
    values, basis, residuals, errors = _audit(G, K, vectors, tolerance)
    split = -1.0 / factor
    if not (np.all(values[:-1] + errors[:-1] < split) and split < values[-1] - errors[-1]):
        raise ArithmeticError("Mode group disagrees with inertia or touches the gap.")
    if not first.bound < values[0] <= first.value + max(errors[0], tolerance * abs(first.value)):
        raise ArithmeticError("The group misses the bounded first mode.")
    return Spectrum(values, basis, residuals, errors, first.bound)
