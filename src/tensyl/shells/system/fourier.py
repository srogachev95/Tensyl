"""Hermitian Fourier blocks of the full tangent at an axisymmetric state."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from scipy.linalg import cholesky_banded

from tensyl.core.compiled import jit
from tensyl.shells.element import kernel
from tensyl.shells.system.band import Band

if TYPE_CHECKING:
    from tensyl.shells.drawing.loads import Case
    from tensyl.shells.model import Model
    from tensyl.shells.solution import Solution


def orders_tuple(orders: Iterable[int]) -> tuple[int, ...]:
    values = tuple(orders)
    if not values or any(
        isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 0
        for n in values
    ):
        raise ValueError("Supply at least one nonnegative integer Fourier order.")
    if len(set(values)) != len(values):
        raise ValueError("Fourier orders must be unique.")
    return tuple(map(int, values))


@dataclass(frozen=True, slots=True)
class Restriction:
    """A congruence at each pole followed by elimination of fixed values."""

    fixed: np.ndarray
    ties: tuple[tuple[int, int, complex], ...]
    mask: np.ndarray

    def apply(self, band: np.ndarray, diagonal=1.0):
        for kept, removed, ratio in self.ties:
            # A pole touches only the first or last element. Apply T* K T
            # to that square without constructing a global transformation.
            width = band.shape[0]
            start = 0 if kept < 6 else band.shape[1] - width
            i, j = np.tril_indices(width)
            matrix = np.zeros((width, width), dtype=complex)
            matrix[i, j] = band[i - j, j + start]
            matrix += np.tril(matrix, -1).conj().T
            a, b = kept - start, removed - start
            matrix[:, a] += ratio * matrix[:, b]
            matrix[a, :] += ratio.conjugate() * matrix[b, :]
            band[i - j, j + start] = matrix[i, j]
        band[self.mask] = 0.0
        band[0, self.fixed] = diagonal
        return band

    def expand(self, vector):
        out = np.array(vector, copy=True)
        out[self.fixed] = 0.0
        for a, b, ratio in self.ties:
            out[b] = ratio * out[a]
        return out


def _rigid_motion(case, mesh, pin_translation, tilt_held, fixed):
    # Remove only rigid motions left by the support choice. A freely
    # tilting dead-loaded column needs a physical lateral support.
    if case.axial_force and not tilt_held and len(pin_translation) < 2:
        raise ValueError(
            "Order 1 under axial force needs a tilt restraint or two lateral supports."
        )
    if not pin_translation:
        fixed.append(2)
        pin_translation.append(0)
    if not tilt_held and len(pin_translation) == 1:
        fixed.append(mesh.size - 4 if pin_translation[0] == 0 else 2)


def restriction(model: Model, case: Case, n: int) -> Restriction:
    """Regularity in cylindrical components of Re(q exp(i n theta)).

    The Cartesian transverse components contain orders n-1 and n+1.
    A smooth scalar of order m vanishes as r**abs(m). This leaves a
    value for order one and a first derivative for order two at a pole.
    """
    mesh = model._mesh
    if n == 0:
        return Restriction(model._band.fixed, (), model._band.mask)
    fixed = []
    ties = []
    pin_translation = []
    tilt_held = False
    for j, edge in [(0, model.start), (mesh.size - 6, model.end)]:
        if edge is None:
            if n == 1:
                fixed.extend((j, j + 1, j + 4, j + 5))
                ties.append((j + 2, j + 4, 1j))
            elif n == 2:
                fixed.extend((j, j + 2, j + 3, j + 4, j + 5))
                tr = mesh.nodes[0 if j == 0 else -1, 3]
                ties.append((j + 1, j + 5, 1j * tr))
            else:
                fixed.extend(range(j, j + 6))
            continue
        if edge.axial or case.caps:
            fixed.append(j)
            tilt_held = True
        if edge.radial:
            fixed.append(j + 2)
        if edge.circumferential:
            fixed.append(j + 4)
        if edge.rotation:
            fixed.append(j + 3)
            tilt_held = True
        if edge.radial or edge.circumferential:
            pin_translation.append(j)
    for at, edge in model.supports.items():
        fixed.extend(at._held(mesh, edge))
        tilt_held |= edge.axial or edge.rotation
        if edge.radial or edge.circumferential:
            pin_translation.append(mesh.translations[at._node(mesh), 0])
    if n == 1:
        _rigid_motion(case, mesh, pin_translation, tilt_held, fixed)
    indices = np.array(sorted(set(fixed)), dtype=int)
    band = Band(mesh.indices, mesh.size, indices)
    return Restriction(indices, tuple(ties), band.mask)


def positive(band: np.ndarray) -> bool:
    """Test constrained positive definiteness on the requested space."""
    if not np.isfinite(band).all():
        raise ArithmeticError("Non-finite Fourier tangent.")
    try:
        cholesky_banded(band, lower=True, check_finite=False)
    except np.linalg.LinAlgError:
        return False
    return True


def polynomial(model, q, case, fraction):
    """Collect one band polynomial for all orders on an axisymmetric field."""
    m = model._mesh
    raw_q = q[m.indices]
    joint = m.joints.axis(raw_q) if m.joints else None
    physical = joint.local if joint else raw_q
    args = model._args(case, fraction)
    local = kernel.modal_coefficients(physical, *args)
    if joint:
        local = joint.polynomial(local, kernel.residual(physical, *args))
    if not np.isfinite(local).all():
        raise ArithmeticError("Non-finite Fourier coefficients.")
    raw = Band(m.indices, m.size, np.empty(0, dtype=int))
    return np.stack([raw.assemble(local[:, i]) for i in range(local.shape[1])])


def evaluate(coefficients, n, conditions):
    k0, k1, k2, k3, k4 = coefficients[:5]
    if n == 0:
        return conditions.apply(k0.copy())
    n2 = float(n) ** 2
    if len(coefficients) == 7:
        k3 = k3 + n2 * coefficients[5]
        k4 = k4 + n2 * coefficients[6]
    block = (k0 + n2 * (k2 + n2 * k4)) + 1j * n * (k1 + n2 * k3)
    block[0] = block[0].real
    return conditions.apply(block)


@jit
def real_phase(coefficients, azimuthal):
    """Test phase parity on (power, column, lower diagonal) before rephasing."""
    powers, n, width = coefficients.shape
    for k in range(powers):
        for j in range(n):
            for d in range(min(width, n - j)):
                cross = azimuthal[j] != azimuthal[j + d]
                if cross != (k % 2 == 1) and coefficients[k, j, d] != 0.0:
                    return False
    return True


def real_coefficients(coefficients, azimuthal=None):
    """Change the phase of both circumferential DOFs by i when this is exactly real.

    In the lower band, an even coefficient must join like phases and
    an odd coefficient opposite phases. A single off-axis term selects
    the complex path, regardless of size. No symmetry tolerance is used.
    """
    if azimuthal is None:
        azimuthal = np.arange(coefficients.shape[2]) % 6 >= 4
    if not real_phase(coefficients.transpose(0, 2, 1), azimuthal):
        return None
    transformed = coefficients.copy()
    # conj(P_i) * i * P_j for P=diag(1,1,1,1,i,i).
    transformed[1::2] *= np.where(azimuthal, -1.0, 1.0)
    return transformed


def real_band(coefficients, n, conditions):
    """Evaluate a rephased polynomial for a space without complex pole ties."""
    if conditions.ties:
        raise ValueError("Use the complex band for harmonic pole constraints.")
    block = coefficients[-1].copy()
    for j in range(len(coefficients) - 2, -1, -1):
        block *= n
        block += coefficients[j]
    return conditions.apply(block)


def nonpositive(coefficients, orders, condition, azimuthal):
    """Scan only the sign of the constrained quadratic form, retaining complex witnesses."""
    real = real_coefficients(coefficients, azimuthal) if len(orders) > 3 else None
    failed = []
    for n in orders:
        bc = condition(n)
        if real is not None and n and not bc.ties:
            band = real_band(real, n, bc)
        else:
            band = evaluate(coefficients, n, bc)
        if not positive(band):
            failed.append(n)
    return tuple(failed)


class FourierTangent:
    """Prepare one band polynomial for all circumferential orders."""

    def __init__(self, solution: Solution):
        if solution.geometry != "nonlinear":
            raise ValueError("Use geometrically nonlinear equilibrium for updated stability.")
        self.solution = solution
        self.coefficients = polynomial(solution.model, solution._q, solution.case, 1.0)
        self._restraints: dict[int, Restriction] = {}

    def constraints(self, n: int) -> Restriction:
        key = min(3, n)
        if key not in self._restraints:
            self._restraints[key] = restriction(self.solution.model, self.solution.case, key)
        return self._restraints[key]

    def band(self, n: int):
        return evaluate(self.coefficients, n, self.constraints(n))

    def unstable(self, orders: Iterable[int]) -> tuple[int, ...]:
        return nonpositive(
            self.coefficients, tuple(orders), self.constraints, self.solution.model._mesh.azimuthal
        )
