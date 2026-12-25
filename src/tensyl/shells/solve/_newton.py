"""Shared load stepping and equilibrium checks for banded shell tangents."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any, NamedTuple, Protocol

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


class System(Protocol):
    """A constrained residual and tangent at one set of free coordinates.

    A correction returns dimensionless norms of force and displacement.
    Each implementation retains its matrix storage, constraints and trial
    coordinates. Only the sparse system needs a backtracking step.
    """

    def begin(self, fraction: float) -> None: ...
    def correction(self, tolerance: float) -> tuple[float, float]: ...
    def advance(self) -> None: ...
    def linear_update(self) -> float: ...
    def diagnostic(self) -> str: ...


def newton(system: System, case, geometry, steps, max_iterations, tolerance):
    """The same load stepping, acceptance test and iteration limits for all layouts."""
    count = 0
    for step in range(1, steps + 1):
        system.begin(step / steps)
        for _ in range(max_iterations):
            count += 1
            try:
                error, correction = system.correction(tolerance)
            except np.linalg.LinAlgError as exc:
                raise ConvergenceError(
                    f"{case.name!r} has a singular tangent at step {step}. "
                    "Check supports and releases."
                ) from exc
            if not np.isfinite(error) or not np.isfinite(correction):
                raise ConvergenceError(f"{case.name!r} produced a non-finite correction.")
            if geometry == "linear":
                error = system.linear_update()
                if not np.isfinite(error) or error > tolerance:
                    raise ConvergenceError(f"{case.name!r} linear residual {error:.3g}.")
                return count, error, 0.0
            if error <= tolerance and correction <= tolerance:
                break
            system.advance()
        else:
            raise ConvergenceError(
                f"{case.name!r} failed at step {step}/{steps} after {max_iterations} "
                f"iterations, relative residual {error:.3g}, correction {correction:.3g}. "
                f"{system.diagnostic()}"
            )
    return count, error, correction


@dataclass
class BandSystem:
    assemble: Callable
    band: Any
    q: FloatArray
    scale: FloatArray
    length: float
    load_scale: float
    extension: float
    extension_index: int
    iterative: bool
    linear: bool

    def begin(self, fraction):
        self.fraction = fraction
        self.q[self.band.fixed] = 0
        if self.extension:
            self.q[self.extension_index] = self.extension * fraction
        self.reference = fraction * self.load_scale

    def residual_norm(self):
        self.residual = self.total.copy()
        self.residual[self.band.fixed] = 0
        norm = float(np.max(abs(self.residual / self.scale)))
        if self.reference == 0:
            self.reference = norm
        return norm / self.reference if self.reference else norm

    def correction(self, tolerance):
        self.total, self.local = self.assemble(self.q, self.fraction)
        self.K = None if self.iterative else self.band.assemble(self.local)
        if not np.isfinite(self.total).all() or (
            self.K is not None and not np.isfinite(self.K).all()
        ):
            raise ConvergenceError("Reached a non-finite shell state.")
        error = self.residual_norm()
        if self.K is None:
            self.dq = self.local.correction(-self.residual, error, tolerance)
            self.positive = True if self.linear else None
        else:
            self.dq, self.positive = solve(self.K, -self.residual)
        self.motion = float(np.max(abs(self.dq * self.scale))) / self.length
        return error, self.motion

    def advance(self):
        self.q += self.dq

    def linear_update(self):
        self.advance()
        if self.K is not None:
            self.total += self.band.scatter(
                np.einsum("eij,ej->ei", self.local, self.dq[self.band.indices])
            )
        else:
            self.total, _ = self.assemble(self.q, self.fraction)
        return self.residual_norm()

    def diagnostic(self):
        if self.K is not None and self.reference and self.motion < np.finfo(float).eps * 100:
            # Estimate cancellation only for diagnosis. Never change the tolerance.
            j = int(np.argmax(abs(self.residual / self.scale)))
            rounding = np.finfo(float).eps * multiply(np.abs(self.K), np.abs(self.q))[j]
            estimate = rounding / (self.scale[j] * self.reference)
            return (
                f"Worst equation {j}, estimated relative rounding scale "
                f"{estimate:.3g}. Check the shortest elements and tolerance."
            )
        return "Check restraints, step size and mesh."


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
    system = BandSystem(
        assemble,
        band,
        q,
        scale,
        length,
        load_scale,
        case.extension,
        extension_index,
        iterative,
        geometry == "linear",
    )
    count, error, correction = newton(system, case, geometry, steps, max_iterations, tolerance)
    constrained = np.zeros_like(system.total)
    constrained[band.fixed] = system.total[band.fixed]
    return Equilibrium(count, float(error), correction, system.positive, constrained, q, system.K)
