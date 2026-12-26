"""Derivative of the signed modal work on an axisymmetric equilibrium."""

from __future__ import annotations

import numpy as np

from tensyl.core.compiled import jit
from tensyl.shells.element import energy


def _motion(q, v, n, joints):
    """Nodal motion, both phases of its first variation and their summed second variation."""
    motion = np.zeros((len(q), 4, 12), dtype=q.dtype)
    motion[:, 0] = q
    motion[:, 1:3] = v
    if joints is None:
        return motion

    # Carry the step in q through the common tangent plane. In the joint
    # coordinates the angular derivative acts on the opposite phase.
    joint = joints.axis(q)
    motion[:, 0] = joint.local
    elements = joints.elements
    slots = elements[:, None], [3, 9]
    r, i = v[elements, 0], v[elements, 1]
    for phase, value, angular in ((1, r, -n * i), (2, i, n * r)):
        dy = np.einsum("ekaj,ej->eka", joints.D, value) + np.einsum(
            "ekaj,ej->eka", joints.A, angular
        )
        motion[:, phase][slots] += np.einsum("eka,eka->ek", joint.grad, dy)
        motion[:, 3][slots] += np.einsum("eka,ekab,ekb->ek", dy, joint.H, dy)
    return motion


def _fields(q, v, shape, n, joints):
    """Interpolate the motion, keeping Fourier phases separate from the complex step."""
    motion = _motion(q, v, n, joints)
    fields = np.zeros((*shape.shape[:2], 4, 18), dtype=q.dtype)
    value = np.einsum("eqabj,ekj->eqkab", shape, motion)
    fields[..., :9] = value.reshape(*value.shape[:3], 9)
    fields[:, :, 1, 9:15] = -n * fields[:, :, 2, :6]
    fields[:, :, 2, 9:15] = n * fields[:, :, 1, :6]
    fields[:, :, 1:3, 15:] = -n * n * fields[:, :, 1:3, :3]
    return fields


@jit
def _integrate(fields, ref, weights, abd, offset, pressure, measure=True):
    """Sum vᵀ H v + gᵀ a over both phases, without conjugating the step.

    The two phases give twice the azimuthal mean for positive order.
    The absolute contributions bound cancellation near a zero of the work.
    """
    work = np.zeros(len(fields), dtype=fields.dtype)
    scale = np.zeros(len(fields))
    g = np.empty(18, dtype=fields.dtype)
    H = np.empty((18, 18), dtype=fields.dtype)
    for e in range(len(fields)):
        for t in range(len(weights[e])):
            x, r, i, second = fields[e, t]
            energy.hessian(x, ref[e, t], abd[e], offset[e], pressure[e], g, H)
            w = weights[e, t]
            for a in range(18):
                hr, hi = 0.0, 0.0
                for b in range(18):
                    hr += H[a, b] * r[b]
                    hi += H[a, b] * i[b]
                real = w * r[a] * hr
                imag = w * i[a] * hi
                joint = w * g[a] * second[a]
                work[e] += real + imag + joint
                if measure:
                    scale[e] += abs(real) + abs(imag) + abs(joint)
    return work, scale


def _gradient(q, v, n, joints, shape, ref, weights, abd, offset, pressure):
    ref, p = energy.normalize(ref, pressure)
    fields = _fields(q, v, shape, n, joints)
    values = _integrate(fields, ref, weights, abd, offset, p)

    # Each element has its own work, so one step tests the same local
    # coordinate everywhere. Only steps in q change the physical fields.
    fixed = fields.astype(complex)
    q, abd, offset, p = (x.astype(complex) for x in (q, abd, offset, p))
    control = p if pressure.ndim == 2 else p[:, 0]
    slopes = []
    for data in (q, abd, offset, control):
        slope = np.empty(data.shape)
        for index in np.ndindex(data.shape[1:]):
            slot = (slice(None), *index)
            data[slot] += 1e-30j
            trial = _fields(q, v, shape, n, joints) if data is q else fixed
            work, _ = _integrate(trial, ref, weights, abd, offset, p, False)
            slope[slot] = work.imag / 1e-30
            data[slot] -= 1e-30j
        slopes.append(slope)
    return values, tuple(slopes)


def _arguments(state, order, amplitude, *, gradient=False):
    model = state.model
    m = model._mesh
    v = amplitude[m.indices]
    return (
        state._q[m.indices],
        np.stack((v.real, v.imag), axis=1),
        float(order),
        m.joints,
        *model._args(state.case, 1.0, gradient=gradient),
    )


def element_work(state, order, amplitude) -> tuple[float, float]:
    """Evaluate both phases at the integration points without assembling a band."""
    q, v, n, joints, shape, ref, weights, abd, offset, p = _arguments(state, order, amplitude)
    ref, p = energy.normalize(ref, p)
    terms, scale = _integrate(_fields(q, v, shape, n, joints), ref, weights, abd, offset, p)
    return float(terms.sum()), float(scale.sum())


def work_gradient(state, order, amplitude, *, gradient=False):
    """Return W and its derivatives with respect to q, C, thermal load and pressure."""
    args = _arguments(state, order, amplitude, gradient=gradient)
    (values, _), (dq, dC, dT, dp) = _gradient(*args)
    # The energy assumes a symmetric ABD. Only this part acts on a section change.
    dC = 0.5 * (dC + dC.swapaxes(-1, -2))
    return float(values.sum()), state.model._band.scatter(dq), dC, dT, np.sum(dp, axis=0)
