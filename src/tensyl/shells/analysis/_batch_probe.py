"""Evaluate a fixed set of scalar probes across a converged meridian population."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from tensyl.shells.element.mesh import interpolate
from tensyl.shells.results.probe import DISPLACEMENT, FACE, RESULTANT, STRAIN, Peak, Probe
from tensyl.shells.results.solution import axis_strain, station
from tensyl.walls.drawing import Orthogrid
from tensyl.walls.state import von_mises


@dataclass(slots=True)
class Location:
    probe: Probe
    reference: np.ndarray
    shape: np.ndarray
    element: int


def locate(model, probes, *, lands=()):
    result = {}
    for name, probe in probes.items():
        if not isinstance(name, str) or not name.strip() or not isinstance(probe, Probe):
            raise TypeError("Supply a mapping of output names to Probe objects.")
        if probe.region is not None and probe.part not in lands:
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
    t = data.dimensions["skin_thickness" if isinstance(wall, Orthogrid) else "thickness"][ids, None]
    if probe.quantity == "axial_stress":
        if not isinstance(wall, Orthogrid):
            raise ValueError("A bare skin has no members.")
        if probe.member not in (0, 1, "stringer", "ring"):
            raise ValueError("Choose stringer, ring or index 0 or 1 on an orthogrid.")
        i = int(probe.member in (1, "ring"))
        h = data.dimensions["total_height"][ids, None]
        sign = 1.0 if wall.side == "outward" else -1.0
        fiber = {"inward": -1.0, "outward": 1.0, "centroid": 0.0}[probe.fiber]
        z = 0.5 * (sign * h + fiber * (h - t))
        return material.E * (eta[..., i] + z * eta[..., 3 + i] - alpha * dt)
    z = t * (0.5 if probe.fiber == "outward" else -0.5)
    if not isinstance(wall, Orthogrid):
        z = z + data.dimensions["offset"][ids, None]
    strain = eta[..., :3] + z[..., None] * eta[..., 3:]
    strain[..., :2] -= (alpha * dt)[..., None]
    stress = strain @ material.plane_stress_stiffness().T
    return (
        von_mises(stress)
        if probe.quantity == "von_mises"
        else stress[..., FACE.index(probe.quantity)]
    )


@dataclass(slots=True)
class Grid:
    reference: np.ndarray
    shape: np.ndarray
    u: np.ndarray
    elements: slice


def prepare_queries(model, probes):
    """Build each requested grid once, independently of candidate and load."""
    fixed = {}
    grids = {}
    peaks = {}
    for name, p in probes.items():
        if not isinstance(p, Peak):
            fixed[name] = p
            continue
        if not isinstance(name, str) or not name.strip():
            raise TypeError("Supply a nonempty peak name.")
        if p.region is not None or p.angles not in (None, 1):
            raise ValueError("Use an axisymmetric peak for a design sweep.")
        key = (p.part, p.samples_per_element)
        if key not in grids:
            if p.part not in model.assembly.parts:
                raise ValueError(f"Unknown peak part {p.part!r}.")
            part = model.assembly.parts[p.part]
            e = np.arange(part.elements)
            local = np.broadcast_to(
                np.linspace(0.0, 1.0, p.samples_per_element), (len(e), p.samples_per_element)
            )
            ref, shape, _ = interpolate(part, e, local)
            grids[key] = Grid(
                ref, shape, part._parameter(e, local).ravel(), model._mesh.spans[p.part]
            )
        peaks.setdefault(key, []).append((name, p, p._targets()))
    return locate(model, fixed), grids, peaks


def peak_columns(probes):
    import polars as pl

    columns = {}
    for name, p in probes.items():
        if isinstance(p, Peak):
            columns[name + ".u"] = pl.Float64
            columns[name + ".side"] = pl.String
            if p._targets()[0].fiber is not None:
                columns[name + ".fiber"] = pl.String
            if p._all_members:
                columns[name + ".member"] = pl.Int64
    return columns


def _field(grid, local):
    """One strain evaluation per part and sampling rule, over the whole batch."""
    value = np.einsum("eqijk,bek->beqij", grid.shape, local[:, grid.elements])
    ref = np.broadcast_to(grid.reference, (*value.shape[:-2], 4))
    strain = axis_strain(value.reshape(-1, 3, 3), ref.reshape(-1, 4), False)
    return value[..., 0, :].reshape(len(local), -1, 3), strain.reshape(len(local), -1, 6)


def _values(probe, ids, element, field, dt, model, batch, inputs, absent):
    """Read one feature over one or many stations of a uniform section."""
    displacement, eta = field
    quantity = probe.quantity
    if quantity in DISPLACEMENT:
        return displacement[..., DISPLACEMENT.index(quantity)]
    if quantity in STRAIN:
        return eta[..., STRAIN.index(quantity)]
    if quantity in RESULTANT:
        j = RESULTANT.index(quantity)
        part = inputs.part[element]
        return (
            np.einsum("bi,bqi->bq", inputs.abd[ids, part, j], eta)
            - inputs.thermal[ids, part, j, None]
        )
    data = batch.parts.get(probe.part)
    if data is None:
        return _prepared(model.assembly.parts[probe.part].section, probe, eta, dt)
    if data.sections is None:
        return _drawing(data, ids, probe, eta, dt)
    values = np.full(eta.shape[:-1], np.nan)
    for j, i in enumerate(ids):
        try:
            values[j] = _prepared(data.sections[i], probe, eta[j], dt[j, 0])
        except (ValueError, IndexError):
            absent[j] = True
    return values


def _member_peaks(peak, data, base, ids, eta, dt, missing, name):
    """Catalog rows can have different member counts. Avoid padding their fields."""
    valid, extremes, columns = [], [], []
    for j, i in enumerate(ids):
        section = base if data is None else data.sections[i]
        try:
            state = section.evaluate(
                strain=eta[j, :, :3], curvature=eta[j, :, 3:], delta_temperature=dt[j, 0]
            )
            values = peak._member_fields(state).ravel()
        except (ValueError, IndexError):
            missing[i] += f"{name}.unavailable "
            continue
        if not np.isfinite(values).all():
            missing[i] += f"{name}.nonfinite "
            continue
        index = peak._indices(values)
        valid.append(i)
        extremes.append(values[index])
        columns.append(index)
    return np.asarray(valid, dtype=int), np.asarray(extremes), np.asarray(columns, dtype=int)


def _peak_columns(model, grids, peaks, ids, local, batch, dt, count, evaluate, output, missing):
    """Record each signed extremum with its physical station, face and member."""
    for key, group in peaks.items():
        grid = grids[key]
        if len(ids):
            field = _field(grid, local)
        for name, peak, targets in group:
            y = output[name] = np.full(count, np.nan)
            u = output[name + ".u"] = np.full(count, np.nan)
            side = output[name + ".side"] = np.full(count, None, dtype=object)
            fiber = None
            if targets[0].fiber is not None:
                fiber = output[name + ".fiber"] = np.full(count, None, dtype=object)
            member = None
            if peak._all_members:
                member = output[name + ".member"] = np.full(count, None, dtype=object)
            if not len(ids):
                continue
            data = batch.parts.get(peak.part)
            if member is not None and (data is None or data.sections is not None):
                base = model.assembly.parts[peak.part].section
                valid, extremes, j = _member_peaks(
                    peak, data, base, ids, field[1], dt, missing, name
                )
                y[valid] = extremes
            else:
                # The physical orthogrid has exactly two named families.
                probes = (
                    targets
                    if member is None
                    else targets + tuple(replace(t, member=1) for t in targets)
                )
                observed = evaluate(name, probes, grid.elements.start, field)
                if observed is None:
                    continue
                valid, values = observed
                j = peak._indices(values)
                y[valid] = values[np.arange(len(valid)), j]
            face, station_index = np.divmod(j, len(grid.u))
            if member is not None:
                members, face = np.divmod(face, len(targets))
                member[valid] = members
            u[valid] = grid.u[station_index]
            side[valid] = np.where(
                (station_index + 1) % peak.samples_per_element == 0, "left", "right"
            )
            if fiber is not None:
                fiber[valid] = np.asarray([p.fiber for p in targets])[face]


def readings(model, queries, batch, inputs, results):
    """Failed solves and unsupported features receive a null, never a false zero."""
    fixed, grids, peaks = queries
    cases = inputs.cases
    m = model._mesh
    ids = np.flatnonzero(results.error == "")
    dt = np.array([case.delta_temperature for case in cases])[ids, None]
    output = {}
    missing = np.full(len(cases), "", object)
    if not fixed and not peaks:
        return output, missing
    raw = results.q[ids][:, m.indices]
    local = m.joints.axis(raw).local if m.joints and len(ids) else raw

    def evaluate(name, targets, element, field):
        absent = np.zeros(len(ids), dtype=bool)
        try:
            values = np.stack(
                [
                    _values(p, ids, element, field, dt, model, batch, inputs, absent)
                    for p in targets
                ],
                axis=1,
            )
        except (ValueError, IndexError):
            missing[ids] += f"{name}.unavailable "
            return None
        valid = np.isfinite(values).all(axis=(1, 2))
        missing[ids[absent]] += f"{name}.unavailable "
        missing[ids[~valid & ~absent]] += f"{name}.nonfinite "
        return ids[valid], values[valid].reshape(
            int(np.sum(valid)), values.shape[1] * values.shape[2]
        )

    cache = {}
    for name, location in fixed.items():
        y = output[name] = np.full(len(cases), np.nan)
        if not len(ids):
            continue
        p = location.probe
        key = (p.part, p.u, p.side)
        if key not in cache:
            value = np.einsum("ijk,nk->nij", location.shape, local[:, location.element])
            ref = np.broadcast_to(location.reference, (len(ids), 4))
            cache[key] = value[:, 0, None, :], axis_strain(value, ref, False)[:, None, :]
        observed = evaluate(name, (p,), location.element, cache[key])
        if observed is not None:
            valid, readings = observed
            y[valid] = readings[:, 0]
    _peak_columns(model, grids, peaks, ids, local, batch, dt, len(cases), evaluate, output, missing)
    # A nullable NumPy object array starting with a failed row can be
    # inferred as a Polars Object even with a String schema override.
    # Convert the label columns only. Keep numeric arrays contiguous.
    for name, column in output.items():
        if column.dtype == np.dtype(object):
            output[name] = column.tolist()
    return output, missing
