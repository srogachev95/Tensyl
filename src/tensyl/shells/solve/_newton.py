"""Shared load stepping and equilibrium checks for banded shell tangents."""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from tensyl.core._validation import positive_number
from tensyl.core.typing import FloatArray
from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.system._band import multiply, solve


class Equilibrium(NamedTuple):
    iterations: int
    residual: float
    correction: float
    positive: bool | None
    constrained: FloatArray
    q: FloatArray
    tangent: FloatArray | None


def controls(steps, max_iterations, tolerance):
    for name, value in (("steps", steps), ("max_iterations", max_iterations)):
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise ValueError(f"{name} must be a positive integer.")
    tolerance = positive_number(tolerance, name="tolerance")
    if tolerance >= 1.0:
        raise ValueError("Use a relative tolerance below 1.")
    return tolerance


def iterate(
    assemble,
    *,
    case,
    geometry,
    steps,
    max_iterations,
    tolerance,
    band,
    scale,
    length,
    load_scale,
    extension_index,
    initial,
    iterative=False,
):
    """Solve the reference linearization or the updated geometric equations.

    assemble(q, fraction) returns the full unbalanced nodal actions and
    the local stiffness blocks or a matrix-free operator. Fixed reactions
    stay available until the displacement correction has been applied.
    """
    if geometry not in ("linear", "nonlinear"):
        raise ValueError("geometry must be 'linear' or 'nonlinear'.")
    tolerance = controls(steps, max_iterations, tolerance)
    if geometry == "linear" and (steps != 1 or initial is not None):
        raise ValueError("A linear solve takes one step from the reference.")
    if initial is not None and steps != 1:
        raise ValueError("Warm starts require steps=1.")
    q = initial.copy() if initial is not None else np.zeros(band.size)
    fixed = band.fixed
    count = 0
    for step in range(1, steps + 1):
        fraction = step / steps
        q[fixed] = 0.0
        if case.extension:
            q[extension_index] = case.extension * fraction
        reference_load = fraction * load_scale
        for _ in range(max_iterations):
            count += 1
            total, k = assemble(q, fraction)
            K = None if iterative else band.assemble(k)
            if not np.isfinite(total).all() or (K is not None and not np.isfinite(K).all()):
                raise ConvergenceError(f"{case.name!r} reached a non-finite shell state.")
            residual = total.copy()
            residual[fixed] = 0.0
            force_norm = float(np.max(np.abs(residual / scale)))
            if reference_load == 0.0:
                reference_load = force_norm
            error = force_norm / reference_load if reference_load else force_norm
            try:
                if K is not None:
                    dq, positive = solve(K, -residual)
                else:
                    dq = k.correction(-residual, error, tolerance)
                    # Only the direct solve factors the full updated tangent.
                    positive = True if geometry == "linear" else None
            except np.linalg.LinAlgError as exc:
                raise ConvergenceError(
                    f"{case.name!r} has a singular tangent at step {step}."
                ) from exc
            if not np.isfinite(dq).all():
                raise ConvergenceError(f"{case.name!r} produced a non-finite correction.")
            correction = float(np.max(abs(dq * scale))) / length
            if geometry == "linear":
                q += dq
                if K is not None:
                    total += band.scatter(np.einsum("eij,ej->ei", k, dq[band.indices]))
                else:
                    total, _ = assemble(q, fraction)
                residual = total.copy()
                residual[fixed] = 0.0
                norm = float(np.max(abs(residual / scale)))
                error = norm / reference_load if reference_load else norm
                correction = 0.0
                if error > tolerance:
                    raise ConvergenceError(f"{case.name!r} linear residual {error:.3g}.")
                break
            if error <= tolerance and correction <= tolerance:
                break
            q += dq
        else:
            detail = "Check restraints, step size and mesh."
            if K is not None and reference_load and correction < np.finfo(float).eps * 100:
                # Local roundoff scale for the worst free equation. This
                # is diagnostic only. It never changes the convergence test.
                j = int(np.argmax(abs(residual / scale)))
                rounding = np.finfo(float).eps * multiply(np.abs(K), np.abs(q))[j]
                estimate = rounding / (scale[j] * reference_load)
                detail = (
                    f"Worst equation {j}, estimated relative rounding scale "
                    f"{estimate:.3g}. Check the shortest elements and tolerance."
                )
            raise ConvergenceError(
                f"{case.name!r} failed at step {step}/{steps} after {max_iterations} "
                f"iterations, relative residual {error:.3g}, correction {correction:.3g}. "
                f"{detail}"
            )
    constrained = np.zeros_like(total)
    constrained[fixed] = total[fixed]
    return Equilibrium(count, float(error), correction, positive, constrained, q, K)
