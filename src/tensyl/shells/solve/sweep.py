"""Solve each design and check its Fourier orders on the same worker.

Only the meridian coordinates and the requested verdicts survive a solve.
The Newton bands and the polynomial for all orders belong to one worker,
so their storage depends on the mesh and thread count.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
from numba import prange

from tensyl.core.compiled import jit, parallel
from tensyl.shells.element import energy, kernel
from tensyl.shells.system import cholesky, order_scan
from tensyl.shells.system.fourier import orders_tuple


@dataclass(slots=True)
class Inputs:
    cases: tuple
    part: np.ndarray
    abd: np.ndarray
    thermal: np.ndarray
    pressure: np.ndarray
    axial: np.ndarray
    extension: np.ndarray
    error: np.ndarray


@dataclass(slots=True)
class Sweep:
    q: np.ndarray
    iterations: np.ndarray
    residual: np.ndarray
    correction: np.ndarray
    positive: np.ndarray
    error: np.ndarray
    failed: np.ndarray
    indeterminate: np.ndarray


def inputs(model, batch, cases) -> Inputs:
    """Keep one section per part for each pair, even on a refined mesh."""
    m = model._mesh
    count = len(batch.ids)
    parts = m.assembly.parts
    part = np.empty(len(m.indices), dtype=np.int64)
    abd = np.empty((count, len(parts), 6, 6))
    thermal = np.empty((count, len(parts), 6))
    delta = np.array([c.delta_temperature for c in cases], dtype=float)
    error = batch.error.copy()
    for i, (name, shell) in enumerate(parts.items()):
        span = m.spans[name]
        part[span] = i
        if name in batch.parts:
            data = batch.parts[name]
            abd[:, i] = data.abd
            thermal[:, i] = data.thermal
            known = data.expansion
        else:
            abd[:, i] = m.abd[span.start]
            thermal[:, i] = m.thermal[span.start]
            known = np.full(count, shell.wall.thermal is not None)
        error[(error == "") & ~known & (delta != 0.0)] = f"{name}.missing_expansion"
    # Rejected section rows can contain infinities. Keep them out of
    # even the preliminary scaling calculations.
    abd[error != ""] = 0.0
    thermal[error != ""] = 0.0
    thermal *= delta[:, None, None]
    pressure = np.array([(c.pressure, c.pressure_gradient) for c in cases], dtype=float)
    axial = np.array([c.axial_force for c in cases], dtype=float)
    extension = np.array([c.extension for c in cases], dtype=float)
    return Inputs(tuple(cases), part, abd, thermal, pressure, axial, extension, error)


class _Mesh(NamedTuple):
    indices: np.ndarray
    part: np.ndarray
    joint: np.ndarray
    D: np.ndarray
    A: np.ndarray
    shape: np.ndarray
    reference: np.ndarray
    weights: np.ndarray
    fixed: np.ndarray
    width: int
    scale: np.ndarray
    length: float


def _mesh(model, data):
    m = model._mesh
    joint = np.full(len(m.indices), -1, dtype=np.int64)
    if m.joints:
        joint[m.joints.elements] = np.arange(len(m.joints.elements))
        D, A = m.joints.D, m.joints.A
    else:
        D = A = np.empty((0, 2, 6, 12))
    reference, _ = energy.normalize(m.graded_reference, data.pressure)
    return _Mesh(
        m.indices,
        data.part,
        joint,
        D,
        A,
        m.shape,
        reference,
        m.weights,
        model._band.fixed,
        model._band.width,
        model._scale,
        float(model._length),
    )


class _Element(NamedTuple):
    raw: np.ndarray
    local: np.ndarray
    P: np.ndarray
    Q: np.ndarray
    H: np.ndarray
    force: np.ndarray
    tangent: np.ndarray
    pulled: np.ndarray
    scratch: np.ndarray


@jit
def _workspace():
    return _Element(
        np.empty(12),
        np.empty(12),
        np.empty((12, 12)),
        np.empty((12, 12)),
        np.empty((2, 6, 6)),
        np.empty(12),
        np.empty((5, 12, 12)),
        np.empty((7, 12, 12)),
        np.empty((12, 12)),
    )


@jit
def _slope(y, H):
    """Same chart and variations as element.joint, one end at a time."""
    e, b, g, a, d, z = y
    valid = 1.0 + z > 0.0 and (1.0 + e) * (1.0 + z) > a * g
    inv = 1.0 / (1.0 + z) if valid else np.nan
    psi = (d - b * a) * inv
    grad = (b, e - a * g * inv, psi, -b * g * inv, g * inv, -psi * g * inv)
    H[:] = 0.0
    H[0, 1] = 1.0
    H[1, 2] = -a * inv
    H[1, 3] = -g * inv
    H[1, 5] = a * g * inv**2
    H[2, 3] = -b * inv
    H[2, 4] = inv
    H[2, 5] = -psi * inv
    H[3, 5] = b * g * inv**2
    H[4, 5] = -g * inv**2
    H[5, 5] = 2 * psi * g * inv**2
    for i in range(6):
        for j in range(i):
            H[i, j] = H[j, i]
    return b * e + g * psi, grad


@jit
def _joint(work, D, A):
    """Map the two end slopes and form the first variation P + i n Q."""
    P, Q = work.P, work.Q
    P[:] = 0.0
    Q[:] = 0.0
    for i in range(12):
        P[i, i] = 1.0
    slip = False
    y = np.empty(6)
    for end in range(2):
        for a in range(6):
            y[a] = 0.0
            for j in range(12):
                y[a] += D[end, a, j] * work.raw[j]
        slope, grad = _slope(y, work.H[end])
        slot = 3 + 6 * end
        work.local[slot] += slope
        for a in range(6):
            for j in range(12):
                P[slot, j] += grad[a] * D[end, a, j]
                Q[slot, j] += grad[a] * A[end, a, j]
        for j in range(12):
            slip |= Q[slot, j] != 0.0
    return slip


@jit
def _congr(left, matrix, right, scratch, result, sign):
    """Accumulate sign * left.T @ matrix @ right into one local block."""
    scratch[:] = 0.0
    for i in range(12):
        for k in range(12):
            x = matrix[i, k]
            if x != 0.0:
                for j in range(12):
                    scratch[i, j] += x * right[k, j]
    for k in range(12):
        for i in range(12):
            x = sign * left[k, i]
            if x != 0.0:
                for j in range(12):
                    result[i, j] += x * scratch[k, j]


@jit
def _second(work, left, right, result, skew):
    """Add the force times the second variation of each joint slope."""
    for end in range(2):
        f = work.force[3 + 6 * end]
        for a in range(6):
            for b in range(6):
                h = f * work.H[end, a, b]
                if h == 0.0:
                    continue
                for i in range(12):
                    x = h * left[end, a, i]
                    if x != 0.0:
                        for j in range(12):
                            v = x * right[end, b, j]
                            result[i, j] += v
                            if skew:
                                result[j, i] -= v


@jit
def _pull(work, D, A, modal, slip):
    """Pull back a tangent or its polynomial in the same real coefficients.

    For power k the cross term P.T K Q - Q.T K P enters k+1. Its
    sign alternates because odd coefficients already carry a factor i.
    Q.T K Q enters k+2 with positive sign, up to degree six.
    """
    P, Q, out = work.P, work.Q, work.pulled
    count = 1 if not modal else (7 if slip else 5)
    out[:count] = 0.0
    for k in range(5 if modal else 1):
        block = work.tangent[k]
        _congr(P, block, P, work.scratch, out[k], 1.0)
        if modal and slip:
            sign = 1.0 if k % 2 == 0 else -1.0
            _congr(P, block, Q, work.scratch, out[k + 1], sign)
            _congr(Q, block, P, work.scratch, out[k + 1], -sign)
            _congr(Q, block, Q, work.scratch, out[k + 2], 1.0)
    _second(work, D, D, out[0], False)
    if modal:
        _second(work, D, A, out[1], True)
        _second(work, A, A, out[2], False)
    else:
        for i in range(12):
            f = 0.0
            for j in range(12):
                f += P[j, i] * work.force[j]
            work.raw[i] = f
        work.force[:] = work.raw
    return count


@jit(inline="always")
def _scatter(band, indices, block):
    for j in range(12):
        column = indices[j]
        for i in range(j, 12):
            band[column, indices[i] - column] += block[i, j]


@jit
def _pin(band, force, fixed):
    order_scan.pin(band, fixed)
    for j in fixed:
        force[j] = 0.0


@jit
def _assemble(mesh, q, abd, thermal, pressure, work, force, bands):
    modal = force is None
    powers = 5 if modal else 1
    for e in range(len(mesh.indices)):
        indices = mesh.indices[e]
        for i in range(12):
            work.raw[i] = work.local[i] = q[indices[i]]
        joint = mesh.joint[e]
        slip = joint >= 0 and _joint(work, mesh.D[joint], mesh.A[joint])
        part = mesh.part[e]
        if modal:
            kernel.polynomial(
                work.local,
                mesh.shape[e],
                mesh.reference[e],
                mesh.weights[e],
                abd[part],
                thermal[part],
                pressure,
                work.force,
                work.tangent,
            )
        else:
            kernel.element(
                work.local,
                mesh.shape[e],
                mesh.reference[e],
                mesh.weights[e],
                abd[part],
                thermal[part],
                pressure,
                work.force,
                work.tangent[0],
            )
        if joint >= 0:
            count = _pull(work, mesh.D[joint], mesh.A[joint], modal, slip)
            powers = max(powers, count)
            for k in range(count):
                _scatter(bands[k], indices, work.pulled[k])
        else:
            for k in range(5 if modal else 1):
                _scatter(bands[k], indices, work.tangent[k])
        if not modal:
            for i in range(12):
                force[indices[i]] += work.force[i]
    return powers


_NONFINITE = -1
_SINGULAR = -2
_CORRECTION = -3
_DIAGNOSTICS = {
    _NONFINITE: "nonfinite_tangent",
    _SINGULAR: "singular_tangent",
    _CORRECTION: "nonfinite_correction",
}


@jit
def _update(band, factor, force, scale):
    """Return the force norm and replace the imbalance by the Newton update."""
    if not order_scan.finite(band):
        return _NONFINITE, False, np.nan, np.nan
    norm = 0.0
    for j in range(len(force)):
        if not np.isfinite(force[j]):
            return _NONFINITE, False, np.nan, np.nan
        norm = max(norm, abs(force[j] / scale[j]))
        force[j] = -force[j]
    factor[:] = band
    positive = cholesky.factor(factor) == 0
    if positive:
        cholesky.solve(factor, force)
    elif cholesky.pivoted(band, force):
        return _SINGULAR, False, norm, np.nan
    motion = 0.0
    for j in range(len(force)):
        change = abs(force[j] * scale[j])
        if not np.isfinite(change):
            return _CORRECTION, positive, norm, change
        motion = max(motion, change)
    return 0, positive, norm, motion


@jit
def _equilibrate(mesh, work, q, loads, controls):
    abd, thermal, pressure, axial, extension, scale = loads
    steps, max_iterations, tolerance = controls
    bands = np.empty((1, len(q), mesh.width))
    factor = np.empty((len(q), mesh.width))
    force = np.empty_like(q)
    iterations = 0
    residual = correction = np.nan
    positive = False
    for step in range(1, steps + 1):
        fraction = step / steps
        reference = scale * fraction
        if extension:
            q[-6] = fraction * extension
        offset = thermal * fraction
        p = pressure * fraction
        for _ in range(max_iterations):
            iterations += 1
            bands[:] = 0.0
            force[:] = 0.0
            _assemble(mesh, q, abd, offset, p, work, force, bands)
            force[0] += axial * (fraction / (2 * np.pi))
            force[-6] -= axial * (fraction / (2 * np.pi))
            _pin(bands[0], force, mesh.fixed)
            code, sign, norm, motion = _update(bands[0], factor, force, mesh.scale)
            if code == _NONFINITE:
                return code, iterations, residual, correction, positive
            positive = sign
            if not reference:
                reference = norm
            residual = norm / reference if reference else 0.0
            if code == _SINGULAR:
                return code, iterations, residual, correction, positive
            correction = motion / mesh.length
            if code or not np.isfinite(correction):
                return _CORRECTION, iterations, residual, correction, positive
            if correction <= tolerance and residual <= tolerance:
                break
            for j in range(len(q)):
                q[j] += force[j]
        else:
            return step, iterations, residual, correction, positive
    return 0, iterations, residual, correction, positive


@jit
def _scan(mesh, work, q, loads, restrictions, pair, failed, positive):
    if len(failed) == 0:
        return False
    if len(failed) == 1 and restrictions[0][0] == 0:
        failed[0] = not positive
        return False
    abd, thermal, pressure = loads[:3]
    bands = np.zeros((7 if len(mesh.D) else 5, len(q), mesh.width))
    powers = _assemble(mesh, q, abd, thermal, pressure, work, None, bands)
    return order_scan.scan(bands[:powers], restrictions, pair, failed)


@parallel
def _solve(mesh, loads, controls, restrictions, valid, outputs):
    abd, thermal, pressure, axial, extension, scale = loads
    q, iterations, residual, correction, positive, codes, failed, indeterminate = outputs
    for i in prange(len(valid)):
        if valid[i]:
            work = _workspace()
            pair = abd[i], thermal[i], pressure[i], axial[i], extension[i], scale[i]
            code, count, r, c, sign = _equilibrate(mesh, work, q[i], pair, controls)
            codes[i] = code
            iterations[i] = count
            residual[i] = r
            correction[i] = c
            positive[i] = sign
            if code == 0:
                indeterminate[i] = _scan(mesh, work, q[i], pair, restrictions, i, failed[i], sign)


def _load_scale(model, data):
    """Scale by the largest load per radian, including both ends of a gradient."""
    radius = float(model._mesh.nodes[:, 1].max())
    length = model.assembly.length
    p, slope = data.pressure.T
    imposed = data.extension != 0.0
    thrust = np.zeros_like(p)
    if imposed.any():
        axial = np.max(data.abd[imposed, :, 0, 0], axis=1)
        thrust[imposed] = abs(data.extension[imposed]) / length * axial * radius
    return np.maximum.reduce(
        [
            abs(data.axial) / (2 * np.pi),
            np.maximum(abs(p), abs(p + slope * length)) * radius**2,
            np.max(abs(data.thermal[:, :, :3]), axis=(1, 2)) * radius,
            thrust,
        ]
    )


def run(
    model, inputs: Inputs, orders, *, steps, max_iterations, tolerance, restrictions=None
) -> Sweep:
    """Keep a failed equilibrium separate from an indeterminate order check."""
    if restrictions is None:
        orders = () if orders is None else orders_tuple(orders)
        restrictions = order_scan.constraints(model, inputs.cases, orders)
    mesh = _mesh(model, inputs)
    loads = (
        inputs.abd,
        inputs.thermal,
        inputs.pressure,
        inputs.axial,
        inputs.extension,
        _load_scale(model, inputs),
    )
    count = len(inputs.cases)
    error = inputs.error.copy()
    q = np.zeros((count, model._band.size))
    iterations = np.zeros(count, dtype=np.int64)
    residual = np.full(count, np.nan)
    correction = np.full(count, np.nan)
    positive = np.zeros(count, dtype=bool)
    codes = np.zeros(count, dtype=np.int64)
    failed = np.zeros((count, len(restrictions[0])), dtype=bool)
    indeterminate = np.zeros(count, dtype=bool)
    outputs = q, iterations, residual, correction, positive, codes, failed, indeterminate
    _solve(
        mesh, loads, (steps, max_iterations, float(tolerance)), restrictions, error == "", outputs
    )
    for i in np.flatnonzero(codes):
        code = codes[i]
        error[i] = f"iteration_limit_step_{code}" if code > 0 else _DIAGNOSTICS[code]
    return Sweep(q, iterations, residual, correction, positive, error, failed, indeterminate)
