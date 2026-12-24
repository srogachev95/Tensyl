"""Evaluate a fixed set of scalar probes across a converged meridian population."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from tensyl.shells.probe import _DISPLACEMENT, _FACE, _RESULTANT, _STRAIN, Probe
from tensyl.shells.solution import _strain, station
from tensyl.walls.drawing import Orthogrid
from tensyl.walls.state import von_mises


@dataclass(slots=True)
class Location:
    probe: Probe
    reference: np.ndarray
    shape: np.ndarray
    element: int


def locate(model, probes):
    result = {}
    for name, probe in probes.items():
        if not isinstance(name, str) or not name.strip() or not isinstance(probe, Probe):
            raise TypeError("Supply a mapping of output names to Probe objects.")
        if probe.region is not None:
            raise ValueError("Choose a region only on a part with longitudinal lands.")
        _, _, _, ref, shape, element = station(model, probe.part, u=probe.u, side=probe.side)
        result[name] = Location(probe, ref[0, 0], shape[0, 0], int(element[0]))
    return result


def _prepared(section, probe, eta, dt):
    """The general recovery path retains the full physical section."""
    state = section.evaluate(strain=eta[..., :3], curvature=eta[..., 3:], delta_temperature=dt)
    return probe._feature(state)


def _drawing(data, ids, probe, eta, dt):
    """Specialize plane stress and F/A + Mz/I for isotropic sheet and rectangular ribs."""
    wall = data.wall
    material = wall.material
    alpha = 0.0 if material.alpha is None else material.alpha
    t = data.dimensions["skin_thickness" if isinstance(wall, Orthogrid) else "thickness"][ids]
    if probe.quantity == "axial_stress":
        if not isinstance(wall, Orthogrid):
            raise ValueError("A bare skin has no members.")
        if probe.member not in (0, 1, "stringer", "ring"):
            raise ValueError("Choose stringer, ring or index 0 or 1 on an orthogrid.")
        i = int(probe.member in (1, "ring"))
        h = data.dimensions["total_height"][ids]
        sign = 1.0 if wall.side == "outward" else -1.0
        fiber = {"inward": -1.0, "outward": 1.0, "centroid": 0.0}[probe.fiber]
        z = 0.5 * (sign * h + fiber * (h - t))
        return material.E * (eta[:, i] + z * eta[:, 3 + i] - alpha * dt)
    z = t * (0.5 if probe.fiber == "outward" else -0.5)
    if not isinstance(wall, Orthogrid):
        z = z + wall.offset
    strain = eta[:, :3] + z[:, None] * eta[:, 3:]
    strain[:, :2] -= (alpha * dt)[:, None]
    stress = strain @ material.plane_stress_stiffness().T
    return (
        von_mises(stress)
        if probe.quantity == "von_mises"
        else stress[:, _FACE.index(probe.quantity)]
    )


def readings(model, locations, batch, cases, coefficients, results):
    """Failed solves and unsupported features receive a null, never a false zero."""
    m = model._mesh
    ids = np.flatnonzero(results.error == "")
    delta = np.array([case.delta_temperature for case in cases])
    abd, thermal, _ = coefficients
    output = {}
    missing = np.full(len(cases), "", object)
    cache = {}
    raw = results.q[ids][:, m.indices]
    local = m.joints.axis(raw).local if m.joints and len(ids) and locations else raw
    for name, location in locations.items():
        values = output[name] = np.full(len(batch.ids), np.nan)
        if not len(ids):
            continue
        probe = location.probe
        element = location.element
        key = (probe.part, probe.u, probe.side)
        if key not in cache:
            q = local[:, element]
            field = np.einsum("ijk,nk->nij", location.shape, q)
            ref = np.broadcast_to(location.reference, (len(q), 4))
            cache[key] = (field[:, 0], _strain(field, ref, False))
        displacement, eta = cache[key]
        quantity = probe.quantity
        if quantity in _DISPLACEMENT:
            values[ids] = displacement[:, _DISPLACEMENT.index(quantity)]
        elif quantity in _STRAIN:
            values[ids] = eta[:, _STRAIN.index(quantity)]
        elif quantity in _RESULTANT:
            j = _RESULTANT.index(quantity)
            values[ids] = (
                np.einsum("ij,ij->i", abd[ids, element, j], eta) - thermal[ids, element, j]
            )
        else:
            data = batch.parts.get(probe.part)
            if data is not None and data.sections is not None:
                for j, i in enumerate(ids):
                    try:
                        values[i] = _prepared(data.sections[i], probe, eta[j], delta[i])
                    except (ValueError, IndexError):
                        missing[i] += f"{name}.unavailable "
            else:
                try:
                    if data is None:
                        values[ids] = _prepared(
                            m.assembly.parts[probe.part].section, probe, eta, delta[ids]
                        )
                    else:
                        values[ids] = _drawing(data, ids, probe, eta, delta[ids])
                except (ValueError, IndexError):
                    missing[ids] += f"{name}.unavailable "
        if not np.isfinite(values[ids]).all():
            for i in ids[~np.isfinite(values[ids])]:
                if f"{name}.unavailable " not in missing[i]:
                    missing[i] += f"{name}.nonfinite "
                values[i] = np.nan
    return output, missing
