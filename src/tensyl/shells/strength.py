"""Case envelopes with replayable locations on physical features."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.core.validity import ValidityThresholds
from tensyl.materials import IsotropicMaterial
from tensyl.walls.state import principal_stresses, von_mises

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.sampling import FieldQueries
    from tensyl.shells.solution import ShellState

_DEFAULT = ValidityThresholds()


def _metrics(state: ShellState, axes, missing):
    """Yield component fields one feature at a time so samples can be released."""
    section = state.section
    for k, name in enumerate(("11", "22", "12")):
        yield ("section", None, None, None, None, "wall", "N" + name), state.membrane_force[..., k]
        yield ("section", None, None, None, None, "wall", "M" + name), state.moment[..., k]
    if not section.layers:
        missing.append("skin_stress_unavailable")
    elif (
        section._stress is not None
        and section._stress.thermal is None
        and np.any(state.delta_temperature != 0)
    ):
        missing.append("skin_expansion_unknown")
    else:
        stress = state.ply_stress(axes=axes)
        for i, layer in enumerate(section.layers):
            for j, side in enumerate(("inward", "outward")):
                info = ("layer", i, layer.ply.label or None, side, getattr(layer, side), axes)
                value = stress[..., i, j, :]
                for k, name in enumerate(("sigma11", "sigma22", "tau12")):
                    yield (*info, name), value[..., k]
                principal = principal_stresses(value)
                yield (*info, "principal_max"), principal[..., 0]
                yield (*info, "principal_min"), principal[..., 1]
                if isinstance(layer.ply.material, IsotropicMaterial):
                    yield (*info, "von_mises"), von_mises(value)
    if section.cell is None:
        return
    ribs = state.recover()
    for i, member in enumerate(section.cell.members):
        label = ribs.labels[i] or None
        z = member.axial_eccentricity
        for name in ("axial_force", "bending_moment", "torque"):
            yield ("member", i, label, "centroid", z, "member", name), getattr(ribs, name)[..., i]
        profile = ribs.profiles[i]
        if profile is None:
            missing.append(f"member_{i}_stress_unavailable")
            continue
        for fiber, dz in (("inward", profile.z_min), ("outward", profile.z_max)):
            yield (
                ("member", i, label, fiber, z + dz, "member", "axial_stress"),
                ribs.axial_stress(member=i, fiber=fiber),
            )


def _rows(state, axes, nodes):
    rows = []
    missing = []
    for meta, values in _metrics(state, axes, missing):
        for kind, flat in (("min", np.argmin(values)), ("max", np.argmax(values))):
            index = np.unravel_index(flat, values.shape)
            side = "left" if index[1] == values.shape[1] - 1 else "right"
            rows.append(
                (
                    *meta,
                    kind,
                    float(values[index]),
                    int(np.searchsorted(nodes, state.u[index[0], 1, 0], side="right") - 1),
                    side,
                    float(state.u[index]),
                    float(state.theta[index]),
                    float(state.x[index]),
                    float(state.radius[index]),
                )
            )
    return rows, missing


def strength(
    solutions: FieldQueries | Iterable[FieldQueries] | Mapping[str, FieldQueries],
    *,
    samples_per_element: int = 4,
    angles: int | None = None,
    axes: Literal["wall", "material"] = "wall",
    thresholds: ValidityThresholds = _DEFAULT,
) -> pl.DataFrame:
    """Sample the extremes of every available feature, part and load case.

    Supply one solution, an iterable, or the mapping from solve_many. Every
    row keeps case, part, component, zero-based element and feature index,
    datum offset z where applicable, station u, angle in radians, region and side
    for exact replay with at(). Missing physical information and smearing
    findings stay in diagnostic. The first sample wins ties. The table
    contains nominal linear elastic stresses and no material allowables.
    """
    import polars as pl

    from tensyl.shells.resolution import _transition, strain_resolution
    from tensyl.shells.sampling import FieldQueries, base_model

    if axes not in ("wall", "material"):
        raise ValueError("Use axes='wall' or 'material' for layer stresses.")
    if isinstance(solutions, FieldQueries):
        source = (solutions,)
    elif isinstance(solutions, Mapping):
        source = solutions.values()
    else:
        source = solutions
    items: list[FieldQueries] = []
    for item in source:
        if not isinstance(item, FieldQueries):
            raise ValueError("Supply solved shell cases.")
        items.append(item)
    if not items:
        raise ValueError("Supply one or more solved shell cases.")
    if len({s.case.name for s in items}) != len(items):
        raise ValueError("Use unique case names for a strength envelope.")
    if any(
        base_model(s).assembly.region_map != base_model(items[0]).assembly.region_map for s in items
    ):
        raise ValueError("Use the same longitudinal lands in one strength envelope.")
    if any(base_model(s).assembly is not base_model(items[0]).assembly for s in items):
        raise ValueError("Use solutions for the same assembly in one strength envelope.")
    output = []
    for solution in items:
        by_part = {}

        def collect(state, destination=by_part, source=solution):
            destination[state.part, state.region] = _rows(
                state, axes, base_model(source).assembly.parts[state.part].stations
            )

        reports = strain_resolution(
            solution, samples_per_element, angles, thresholds, on_sample=collect
        )
        for report in reports:
            rows, missing = by_part[report.part, report.region]
            flags = [*report.findings, *missing]
            convergence = getattr(solution, "convergence", None)
            if convergence and not convergence.resolved:
                flags.append("harmonic_" + convergence.status)
            if solution.positive_definite is None:
                flags.append("equilibrium_tangent_unchecked")
            elif not solution.positive_definite:
                flags.append("nonpositive_equilibrium_tangent")
            ratios = report.p_over_response or (None, None)
            mesh = base_model(solution)._mesh
            locations = {}
            for row in rows:
                u = row[-4]
                if report.pitch is not None and u not in locations:
                    locations[u] = [
                        code.replace("peak_", "extreme_")
                        for code in _transition(mesh, report.part, u, report.pitch[0])
                    ]
                output.append(
                    (
                        solution.case.name,
                        report.part,
                        report.region,
                        *row,
                        solution.geometry,
                        *ratios,
                        report.strain_jump,
                        flags + locations.get(u, []),
                    )
                )
    return pl.DataFrame(
        output,
        orient="row",
        schema={
            "case": pl.String,
            "part": pl.String,
            "region": pl.String,
            "feature": pl.String,
            "index": pl.Int64,
            "label": pl.String,
            "fiber": pl.String,
            "z": pl.Float64,
            "axes": pl.String,
            "quantity": pl.String,
            "extreme": pl.String,
            "value": pl.Float64,
            "element": pl.Int64,
            "side": pl.String,
            "u": pl.Float64,
            "theta": pl.Float64,
            "x": pl.Float64,
            "radius": pl.Float64,
            "geometry": pl.String,
            "meridian_pitch_over_response": pl.Float64,
            "hoop_pitch_over_response": pl.Float64,
            "strain_jump": pl.Float64,
            "diagnostic": pl.List(pl.String),
        },
    )
