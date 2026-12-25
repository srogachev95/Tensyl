"""Case envelopes with replayable locations on physical features."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.core.validity import ValidityThresholds
from tensyl.materials import IsotropicMaterial
from tensyl.shells.results.resolution import _transition, strain_resolution
from tensyl.shells.results.sizing import compare, in_transition
from tensyl.walls.state import principal_stresses, von_mises

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.results.sampling import FieldQueries
    from tensyl.shells.results.solution import ShellState
    from tensyl.walls.state import SectionState

_DEFAULT = ValidityThresholds()


def feature_metrics(state: SectionState, axes: Literal["wall", "material"], missing: list[str]):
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


def _rows(
    state: ShellState,
    axes: Literal["wall", "material"],
    nodes: np.ndarray,
    solution: FieldQueries,
    samples: int,
    angles: int | None,
):
    """Compare matching member fields on the same grid without retaining full extrema maps."""
    from tensyl.shells.results.sampling import sampling_grid

    rows = []
    missing = []
    proof = getattr(solution, "convergence", None)
    previous = proof._previous if proof else None
    common = "unchecked"
    tolerance = proof.limits.output if proof else 0.0
    earlier = dense = old_metrics = dense_metrics = None
    if proof is not None and previous is not None:
        common = proof.history[-1]["comparison"]
        if proof.status == "solver_limit":
            common = "solver_limit"
        earlier = solution._sample(state.part, samples, angles, state.region, replay=previous)
        _, _, theta = sampling_grid(solution, state.part, samples, angles)
        dense = solution.sample(
            state.part,
            samples_per_element=2 * samples - 1,
            angles=2 * len(theta),
            region=state.region,
        )
        old_metrics = feature_metrics(earlier, axes, [])
        dense_metrics = feature_metrics(dense, axes, [])
    for meta, values in feature_metrics(state, axes, missing):
        if old_metrics is not None and dense_metrics is not None:
            old_meta, coarse = next(old_metrics)
            dense_meta, fine = next(dense_metrics)
            if old_meta != meta or dense_meta != meta or coarse.shape != values.shape:
                raise ValueError("Strength fields must describe the same member and grid.")
        for kind, extreme in (("min", np.argmin), ("max", np.argmax)):
            index = np.unravel_index(extreme(values), values.shape)
            side = "left" if index[1] == values.shape[1] - 1 else "right"
            value = float(values[index])
            old = old_u = old_theta = None
            sampling = cross = 0.0
            sites = [state.theta[index]]
            if earlier is not None and dense is not None:
                j = np.unravel_index(extreme(coarse), coarse.shape)
                k = np.unravel_index(extreme(fine), fine.shape)
                old = float(coarse[j])
                old_u, old_theta = float(state.u[j]), float(state.theta[j])
                sites.extend([old_theta, dense.theta[k]])
                sampling = abs(value - float(fine[k]))
                cross = max(abs(old - float(values[j])), abs(value - float(coarse[index])))
            edge = solution.model.space is not None and any(
                in_transition(solution.model.space, t) for t in sites
            )
            result = compare(
                value, old, tolerance, 0.0, common, edge=edge, sampling=sampling, cross_change=cross
            )
            rows.append(
                (
                    (
                        *meta,
                        kind,
                        value,
                        int(np.searchsorted(nodes, state.u[index[0], 1, 0], side="right") - 1),
                        side,
                        float(state.u[index]),
                        float(state.theta[index]),
                        float(state.x[index]),
                        float(state.radius[index]),
                    ),
                    (
                        old,
                        old_u,
                        old_theta,
                        result["change"],
                        result["relative_change"],
                        sampling if old is not None else None,
                        cross if old is not None else None,
                        result["quality"],
                        result["reason"],
                        result["action"],
                        edge,
                        result["numerical"],
                    ),
                )
            )
    return rows, missing


def _cases(
    solutions: FieldQueries | Iterable[FieldQueries] | Mapping[str, FieldQueries],
) -> list[FieldQueries]:
    from tensyl.shells.results.sampling import FieldQueries, base_model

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
    return items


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

    quality is settled, estimate or unavailable on the supplied mesh.
    previous is the earlier signed extreme on the same physical grid.
    change compares those extrema. cross_change checks both locations,
    while sampling_change compares denser reporting on the final field.
    No additional equilibrium is solved.
    """
    import polars as pl

    from tensyl.shells.results.sampling import base_model

    if axes not in ("wall", "material"):
        raise ValueError("Use axes='wall' or 'material' for layer stresses.")
    items = _cases(solutions)
    output = []
    for solution in items:
        by_part = {}

        def collect(state: ShellState, destination=by_part, source=solution):
            destination[state.part, state.region] = _rows(
                state,
                axes,
                base_model(source).assembly.parts[state.part].stations,
                source,
                samples_per_element,
                angles,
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
            for row, comparison in rows:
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
                        *comparison,
                        list(getattr(solution.model, "orders", (0,))),
                        list(convergence._previous[0].orders)
                        if convergence and convergence._previous
                        else None,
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
            "previous": pl.Float64,
            "previous_u": pl.Float64,
            "previous_theta": pl.Float64,
            "change": pl.Float64,
            "relative_change": pl.Float64,
            "sampling_change": pl.Float64,
            "cross_change": pl.Float64,
            "quality": pl.String,
            "reason": pl.String,
            "action": pl.String,
            "edge_transition": pl.Boolean,
            "numerical": pl.String,
            "orders": pl.List(pl.Int64),
            "previous_orders": pl.List(pl.Int64),
        },
    )
