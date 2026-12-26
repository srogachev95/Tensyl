"""Load sharing on either side of a longitudinal change in section."""

from __future__ import annotations

from math import ceil
from typing import TYPE_CHECKING

import numpy as np
import polars as pl
from scipy.special import roots_legendre

from tensyl.shells.drawing.lands import arcs
from tensyl.shells.element import harmonics
from tensyl.shells.results.solution import station
from tensyl.wall.state import _real

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

    from tensyl.shells.solution import Solution
    from tensyl.wall import Section


def _mean(
    state: Solution,
    section: Section,
    value: np.ndarray,
    ref: np.ndarray,
    center: np.ndarray,
    width: np.ndarray,
    quadrature: int,
):
    """Integrate N11 on one interval per station and land in a repeated sector."""
    orders = state.model.orders
    count = max(quadrature, 8 + ceil(orders[-1] * float(np.max(width))))
    if state.model.space.intervals:
        theta, weights = state.model.space.interval_rule(
            float(center - width / 2), float(width), count
        )
    else:
        t, w = roots_legendre(count)
        weights = 0.5 * w
        theta = center[..., None] + 0.5 * width[..., None] * t
    eta, _ = harmonics.response(value, ref, state.model.space, theta, state.geometry)
    load = eta @ section.abd[0]
    if state.case.delta_temperature:
        if section.thermal is None:
            raise ValueError("Supply expansion for each section in a thermal case.")
        load -= section.thermal[0] * state.case.delta_temperature
    return load @ weights, np.max(abs(load), axis=-1)


def pickup(
    state: Solution, part: str, u: ArrayLike, side: str, by_land: bool, quadrature: int
) -> pl.DataFrame:
    model = state.model
    if not any(p == part for p, _ in model.regions):
        raise ValueError(f"Part {part!r} has no longitudinal lands.")
    if type(quadrature) is not int or quadrature < 0:
        raise ValueError("Use a nonnegative integer minimum quadrature order.")
    coords = np.atleast_1d(_real(u, "u"))
    if coords.ndim != 1 or not len(coords):
        raise ValueError("Supply one station or a nonempty vector of stations.")
    u, pos, shell, ref, shape, elements = station(model.base, part, u=coords, side=side)
    if np.any(pos.radius == 0.0):
        raise ValueError("Measure land load sharing away from the exact pole.")
    value = np.einsum("aijk,akm->aijm", shape[:, 0], state._local()[elements])
    repeat = model.repeats
    period = 2 * np.pi / repeat
    rows = []
    for i, station_u in enumerate(u):
        bands = [
            b
            for b in shell.regions
            if (b.start < station_u or b.start == 0 or (station_u == b.start and side == "right"))
            and (b.end > station_u or b.end == 1 or (station_u == b.end and side == "left"))
        ]
        if not bands:
            continue
        r = pos.radius[i]
        intervals = list(arcs(bands, repeat, r))
        groups = {}
        for j, (center, start, end, band) in enumerate(intervals):
            before = intervals[j - 1][2] - (period if j == 0 else 0)
            after = intervals[(j + 1) % len(intervals)][1] + (
                period if j + 1 == len(intervals) else 0
            )
            left, right = max(0.0, (start - before) / 2), max(0.0, (after - end) / 2)
            key = band.name, j if by_land else None
            stats = groups.setdefault(key, np.zeros(6))
            for k, section, c, width in (
                (0, band.wall, center, end - start),
                (1, shell.wall, start - left / 2, left),
                (1, shell.wall, end + right / 2, right),
            ):
                if width <= 1e-14:
                    continue
                average, peak = _mean(
                    state,
                    section,
                    value[i, None],
                    ref[i],
                    np.asarray(c),
                    np.asarray(width),
                    quadrature,
                )
                stats[k] += float(np.asarray(average).item()) * width
                stats[k + 2] += width
                stats[4] = max(stats[4], float(np.asarray(peak).item()))
            stats[5] += repeat
        for (label, index), (fa, fb, wa, wb, scale, copies) in groups.items():
            zero = np.sqrt(np.finfo(float).eps) * scale
            a = fa / wa
            b = fb / wb if wb else None
            valid = b is not None and abs(b) > zero
            share_valid = abs(fa + fb) > zero * (wa + wb)
            flags = []
            if not valid:
                flags.append("acreage_mean_near_zero" if wb else "no_adjacent_acreage")
            if not share_valid:
                flags.append("ring_mean_near_zero" if not by_land else "patch_mean_near_zero")
            rows.append(
                (
                    state.case.name,
                    part,
                    label,
                    side,
                    station_u,
                    pos.x[i],
                    r,
                    index,
                    intervals[index][0] if by_land else None,
                    int(copies),
                    wa / (wa + wb),
                    a,
                    b,
                    fa * r * repeat,
                    fb * r * repeat,
                    a / b if valid else None,
                    fa / (fa + fb) if share_valid else None,
                    flags,
                )
            )
    return pl.DataFrame(
        rows,
        orient="row",
        schema={
            "case": pl.String,
            "part": pl.String,
            "region": pl.String,
            "side": pl.String,
            "u": pl.Float64,
            "x": pl.Float64,
            "radius": pl.Float64,
            "land": pl.Int64,
            "theta": pl.Float64,
            "copies": pl.Int64,
            "land_fraction": pl.Float64,
            "land_mean": pl.Float64,
            "acreage_mean": pl.Float64,
            "land_force": pl.Float64,
            "acreage_force": pl.Float64,
            "pickup": pl.Float64,
            "land_share": pl.Float64,
            "diagnostic": pl.List(pl.String),
        },
    )
