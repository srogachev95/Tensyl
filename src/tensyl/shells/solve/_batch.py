"""Bounded Newton batches for the order-zero block on one common meridian."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import get_lapack_funcs

from tensyl.shells.element import _kernel
from tensyl.shells.system._band import Band, solve

_PBSV = get_lapack_funcs("pbsv", dtype=np.float64)
_I, _J = np.tril_indices(12)
_LEFT = _J < 6
_LI, _LJ = _I[_LEFT], _J[_LEFT]
_RI, _RJ = _I[~_LEFT], _J[~_LEFT]


def bands(local, band=None):
    """Assemble an ensemble of real 12x12 meridian blocks by node.

    Split each lower triangle into columns belonging to the left and
    right node. Within each set the band indices are unique. Two strided
    writes avoid a design-sized integer scatter map and temporary bin sums.
    """
    count, n = local.shape[:2]
    if band is not None and band.width != 12:
        # Joint slopes have independent left and right slots. Scatter by
        # column ownership once per side, without repeating the index map.
        bins = band.bins.reshape(n, -1)
        data = np.zeros((count, band.width * band.size))
        data[:, bins[:, _LEFT]] = local[:, :, _LI, _LJ]
        data[:, bins[:, ~_LEFT]] += local[:, :, _RI, _RJ]
        out = data.reshape(count, band.width, band.size)
        out[:, band.mask] = 0.0
        out[:, 0, band.fixed] = 1.0
        return out
    total = np.zeros((count, 12, n + 1, 6))
    total[:, _LI - _LJ, :-1, _LJ] = local[:, :, _LI, _LJ].transpose(2, 0, 1)
    total[:, _RI - _RJ, 1:, _RJ - 6] += local[:, :, _RI, _RJ].transpose(2, 0, 1)
    out = total.reshape(count, 12, -1)
    if band is not None:
        out[:, band.mask] = 0.0
        out[:, 0, band.fixed] = 1.0
    return out


@dataclass(slots=True)
class Equilibria:
    q: np.ndarray
    iterations: np.ndarray
    residual: np.ndarray
    correction: np.ndarray
    positive: np.ndarray
    error: np.ndarray


def inputs(model, batch, cases):
    """Fill common topology and candidate-dependent linear constitutive data."""
    m = model._mesh
    count = len(batch.ids)
    abd = np.broadcast_to(m.abd, (count, *m.abd.shape)).copy()
    thermal = np.broadcast_to(m.thermal, (count, *m.thermal.shape)).copy()
    delta = np.array([c.delta_temperature for c in cases])
    error = batch.error.copy()
    for name, part in m.assembly.parts.items():
        if name in batch.parts:
            data = batch.parts[name]
            abd[:, m.spans[name]] = data.abd[:, None]
            thermal[:, m.spans[name]] = data.thermal[:, None]
            known = data.expansion
        else:
            known = np.full(count, part.section.thermal is not None)
        error[(error == "") & ~known & (delta != 0.0)] = f"{name}.missing_expansion"
    # Failed rows share the compiled shape but carry zero trial loads. Keep
    # invalid arithmetic out of both residual and diagnostic reductions.
    invalid = error != ""
    abd[invalid] = m.abd
    thermal[invalid] = 0.0
    thermal *= delta[:, None, None]
    pressure = np.array([c.pressure for c in cases])
    if any(c.pressure_gradient for c in cases):
        pressure = np.column_stack((pressure, [c.pressure_gradient for c in cases]))
    axial = np.array([c.axial_force for c in cases])
    extension = np.array([c.extension for c in cases])
    pressure[invalid] = axial[invalid] = extension[invalid] = 0.0
    return (
        (
            abd,
            thermal,
            np.broadcast_to(pressure[:, None], (count, len(m.indices), *pressure.shape[1:])),
        ),
        axial,
        extension,
        error,
    )


def equilibrate(model, coefficients, axial, extension, error, *, steps, max_iterations, tolerance):
    """Independent Newton stopping, pivoting and failure reporting within a static JAX batch."""
    m = model._mesh
    band = model._band
    count = len(error)
    q = np.zeros((count, m.size))
    iterations = np.zeros(count, dtype=int)
    positive = np.zeros(count, dtype=bool)
    residual = np.full(count, np.nan)
    correction = residual.copy()
    abd, thermal, pressure = coefficients
    radius = float(m.nodes[:, 1].max())
    p = pressure[:, 0]
    ref = m.reference
    if p.ndim == 2:
        ref = m.graded_reference
        p = np.maximum(abs(p[:, 0]), abs(p[:, 0] + m.assembly.length * p[:, 1]))
    scale = np.maximum.reduce(
        [
            abs(axial) / (2 * np.pi),
            abs(p) * radius**2,
            np.max(abs(thermal[:, :, :3]), axis=(1, 2)) * radius,
            abs(extension) / m.assembly.length * np.max(abd[:, :, 0, 0], axis=1) * radius,
        ]
    )
    for step in range(1, steps + 1):
        fraction = step / steps
        active = error == ""
        if not active.any():
            break
        if np.any(extension):
            q[active, -6] = fraction * extension[active]
        reference = scale * fraction
        for _ in range(max_iterations):
            iterations[active] += 1
            raw = q[:, m.indices]
            joint = m.joints.axis(raw) if m.joints else None
            F, K = _kernel.batch_derivatives(
                joint.local if joint else raw,
                m.shape,
                ref,
                m.weights,
                abd,
                thermal * fraction,
                pressure * fraction,
            )
            if joint:
                F, K = joint.pull(F, K)
            matrices = bands(K, band)
            force = np.zeros_like(q)
            force[:, m.indices[:, :6]] += F[:, :, :6]
            force[:, m.indices[:, 6:]] += F[:, :, 6:]
            p = axial * (fraction / (2 * np.pi))
            force[:, 0] += p
            force[:, -6] -= p
            force[:, band.fixed] = 0.0
            finite = np.isfinite(matrices).all(axis=(1, 2)) & np.isfinite(force).all(axis=1)
            error[active & ~finite] = "nonfinite_tangent"
            active &= finite
            norm = np.max(abs(force / model._scale), axis=1)
            reference = np.where(reference, reference, norm)
            residual[active] = norm[active] / np.where(reference[active], reference[active], 1.0)
            dq = np.zeros_like(q)
            for i in np.flatnonzero(active):
                # LAPACK exposes a per-system status, so an indefinite
                # intermediate tangent need not reject any other design.
                _, update, info = _PBSV(matrices[i], -force[i], lower=True)
                positive[i] = info == 0
                if info:
                    try:
                        update, positive[i] = solve(matrices[i], -force[i])
                    except np.linalg.LinAlgError:
                        error[i] = "singular_tangent"
                        active[i] = False
                        continue
                dq[i] = update
            correction[active] = np.max(abs(dq[active] * model._scale), axis=1) / model._length
            error[active & ~np.isfinite(correction)] = "nonfinite_correction"
            active &= (error == "") & ((correction > tolerance) | (residual > tolerance))
            if not active.any():
                break
            q[active] += dq[active]
        error[active] = f"iteration_limit_step_{step}"
    return Equilibria(q, iterations, residual, correction, positive, error)


class StabilityScan:
    """Share support maps for all candidate tangents with the same load definitions."""

    def __init__(self, model, cases, orders):
        from tensyl.shells.system._fourier import orders_tuple, restriction

        self.orders = orders_tuple(orders)
        self.mesh = model._mesh
        self.raw = Band(self.mesh.indices, self.mesh.size, np.empty(0, dtype=int))
        self.boundaries = {}
        keys = {min(n, 3) for n in self.orders}
        for case in cases:
            maps = {n: restriction(model, case, n) for n in keys}
            self.boundaries[case.name] = {n: maps[min(n, 3)] for n in self.orders}

    def evaluate(self, coefficients, cases, state):
        from tensyl.shells.system._fourier import nonpositive

        valid = state.error == ""
        result: list[list[int] | None] = [None] * len(cases)
        if not np.any(valid):
            return result
        if self.orders == (0,):
            return [
                ([] if sign else [0]) if ok else None
                for ok, sign in zip(valid, state.positive, strict=True)
            ]
        m = self.mesh
        raw = np.where(valid[:, None], state.q, 0.0)[:, m.indices]
        joint = m.joints.axis(raw) if m.joints else None
        physical = joint.local if joint else raw
        ref = m.graded_reference if coefficients[2].ndim == 3 else m.reference
        args = (m.shape, ref, m.weights, *coefficients)
        local = _kernel.batch_modal(physical, *args)
        if joint:
            local = joint.polynomial(local, _kernel.batch_residual(physical, *args))
        poly = np.stack([bands(local[:, :, i], self.raw) for i in range(local.shape[2])], axis=1)
        del local
        for i in np.flatnonzero(valid):
            try:
                result[i] = list(
                    nonpositive(
                        poly[i],
                        self.orders,
                        self.boundaries[cases[i].name].__getitem__,
                        m.azimuthal,
                    )
                )
            except ArithmeticError:
                # Keep an indeterminate stability result distinct from a resolved
                # equilibrium and from a failed Cholesky pivot.
                continue
        return result
