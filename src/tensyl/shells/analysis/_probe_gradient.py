"""Differentiate a named feature reading at its actual station on the shell."""

from __future__ import annotations

import numpy as np

from tensyl.shells.element import harmonics
from tensyl.shells.element.kinematics import measures
from tensyl.shells.results.probe import DISPLACEMENT, FACE, RESULTANT, STRAIN


def _stress_weight(probe, state, value):
    if probe.quantity != "von_mises":
        return np.eye(3)[FACE.index(probe.quantity)]
    if value == 0:
        raise ValueError(
            "Von Mises stress at zero has no unique gradient. Choose a signed component."
        )
    i = 0 if probe.fiber == "inward" else -1
    x, y, t = state.sheet_stress()[i, i]
    return np.array([x - y * 0.5, y - x * 0.5, 3 * t]) / value


def _section(probe, state, value):
    """Derivative against (strain, curvature, temperature) and a moving fiber."""
    section = state.wall
    name = probe.quantity
    if name in DISPLACEMENT:
        return np.zeros(7), 0.0
    if name in STRAIN:
        return np.eye(7)[STRAIN.index(name)], 0.0
    if name in RESULTANT:
        i = RESULTANT.index(name)
        thermal = 0.0 if section.thermal is None else -section.thermal[i]
        return np.r_[section.abd[i], thermal], 0.0
    strip = probe._strip(section)
    weight = _stress_weight(probe, state, value) if name in FACE else np.array([1.0, 1.0, 0.0])
    response = weight @ strip.law
    z = probe._depth(section.faces, strip)
    thermal = 0.0 if strip.alpha is None else -response @ strip.alpha
    return np.r_[response, z * response, thermal], response @ state.curvature


def _direct(probe, state, keys, derivatives, temperature, dz):
    """Response change before the free shell coordinates are re-equilibrated."""
    result = np.zeros(len(keys))
    source = f"{probe.part}.{state.region}" if state.region not in (None, "acreage") else probe.part
    for i, key in enumerate(keys):
        if key == "delta_temperature":
            result[i] = temperature
        part, _, dimension = key.rpartition(".")
        d = derivatives.get(key)
        if part != source or d is None:
            continue
        if probe.quantity in RESULTANT:
            j = RESULTANT.index(probe.quantity)
            result[i] = d.abd[j] @ np.r_[state.strain, state.curvature]
            if d.thermal is not None:
                result[i] -= state.delta_temperature * d.thermal[j]
        elif dz:
            result[i] = dz * probe._depth(d.faces, probe._strip(state.wall))
    return result


def _nodal(location, q, phi, linear, gradient):
    """Pull a physical reading through the metric, Fourier pair and one-sided shape."""
    p = location.probe
    shape = location.shape
    ref = location.reference
    local = harmonics.fields(np.einsum("ijk,kw->ijw", shape, q), phi, np)
    if ref[0] == 0.0:
        # Smooth axisymmetric limit used by solution._strain. General
        # Fourier values at the axis have already been rejected by at().
        g = np.zeros((6, 3))
        du = local[1] if not linear else np.zeros(3)
        g[1] = (gradient[0] + gradient[1]) * (du + np.array([0.0, ref[2], 0.0]))
        g[2, 0] = (gradient[3] + gradient[4]) * ref[2]
    else:
        # Complex step only on the smooth 18-component physical map.
        # No differencing of large nonlinear solutions or iterative traces.
        step = 1.0e-24
        point = np.zeros_like(local) if linear else local
        field = point + 1j * step * np.eye(18).reshape(18, 6, 3)
        eta, _ = measures(field, ref)
        g = (eta.imag @ gradient / step).reshape(6, 3)
    if p.quantity in DISPLACEMENT:
        g[0, DISPLACEMENT.index(p.quantity)] += 1.0
    nodal = np.einsum("ijk,ij,w->kw", shape, g[:3], phi[0])
    nodal += np.einsum("ijk,ij,w->kw", shape[:2], g[3:5], phi[1])
    nodal += np.einsum("ijk,ij,w->kw", shape[:1], g[5:], phi[2])
    return nodal


def _pullback(location, system, gradient, state):
    model = system.model
    p = location.probe
    if system.coupled:
        t = system.state._station_angles(
            model.assembly.parts[p.part], state.radius, p.theta, state.region
        )
        phi = model.space.at(t)
    else:
        phi = harmonics.basis((0,), p.theta)
    q = system.physical[location.element].reshape(12, -1)
    force = np.zeros_like(system.physical)
    force[location.element] = _nodal(location, q, phi, system.linear, gradient).ravel()
    return system.scatter(force)


def reading(location, system, keys, derivatives):
    p = location.probe
    state = system.state.at(p.part, u=p.u, theta=p.theta, side=p.side, region=p.region)
    for (part, label), land in system.lands.items():
        if (
            part != p.part
            or not land.start <= p.u <= land.end
            or p.quantity in (*DISPLACEMENT, *STRAIN)
        ):
            continue
        moving = any(f"{p.part}.{label}.{x}" in keys for x in ("width", "span", "angle"))
        if moving and abs(land._distance(state.radius, p.theta)) <= land._edge_tol(p.theta):
            raise ValueError(
                "A moving land edge crosses this fixed probe. Move it inside one region "
                "or hold the land extent and angle fixed."
            )
    value = float(p._read(state))
    g, dz = _section(p, state, value)
    direct = _direct(p, state, keys, derivatives, g[6], dz)
    row = _pullback(location, system, g[:6], state)
    if "extension" in keys:
        direct[keys.index("extension")] = row[-6 * system.width]
    return value, direct, row


def ring_reading(location, solution, mapping):
    """Differentiate the probe at fixed drawing through the installed ring map."""
    p = location.probe
    model = solution.model
    state = solution.at(p.part, u=p.u, theta=p.theta, side=p.side, region=p.region)
    value = float(p._read(state))
    gradient, _ = _section(p, state, value)
    t = solution._station_angles(model.assembly.parts[p.part], state.radius, p.theta, state.region)
    phi = model.space.at(t)
    q = mapping.local[location.element]
    nodal = _nodal(location, q, phi, solution.geometry == "linear", gradient[:6])
    raw = np.zeros_like(mapping.raw)
    raw[model._mesh.indices[location.element]] = nodal
    return value, raw.ravel()
