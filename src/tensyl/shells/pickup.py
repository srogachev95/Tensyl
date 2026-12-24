"""Load sharing on either side of a longitudinal change in section."""

from __future__ import annotations

from math import ceil

import numpy as np
import polars as pl
from scipy.special import roots_legendre

from tensyl.shells import _harmonics
from tensyl.shells.solution import station
from tensyl.walls.state import _real


def _mean(state, section, value, ref, center, width, quadrature):
    """Integrate N11 on one interval per station and land in a repeated sector."""
    orders = state.model.orders
    count = max(quadrature, 8 + ceil(orders[-1] * float(np.max(width))))
    t, w = roots_legendre(count)
    theta = center[..., None] + 0.5 * width[..., None] * t
    eta, _ = _harmonics.response(value, ref, orders, theta, state.geometry)
    load = eta @ section.abd[0]
    if state.case.delta_temperature:
        load -= section.thermal.equivalent_load(state.case.delta_temperature)[0]
    return load @ (0.5 * w), np.max(abs(load), axis=-1)


def pickup(state, part, u, side, by_land, quadrature):
    model = state.model
    if part not in model.lands:
        raise ValueError(f"Part {part!r} has no longitudinal lands.")
    if type(quadrature) is not int or quadrature < 0:
        raise ValueError("Use a nonnegative integer minimum quadrature order.")
    coords = np.atleast_1d(_real(u, "u"))
    if coords.ndim != 1 or not len(coords):
        raise ValueError("Supply one station or a nonempty vector of stations.")
    u, pos, shell, ref, shape, elements = station(model.base, part, u=coords, side=side)
    if np.any(pos.radius == 0.0):
        raise ValueError("Measure land load sharing away from the exact pole.")
    land = model.lands[part]
    centers, aperture = land._intervals(pos.radius, model.repeats, "land")
    # One patch per land goes from the midpoint of the preceding panel to
    # that of the following panel. Count each physical arc exactly once.
    width = aperture[:, None]
    adjacent = (land.period - width) / 2
    offset = (width + adjacent) / 2
    value = np.einsum("aijk,akm->aijm", shape[:, 0], state._local()[elements])
    value = value[:, None, None]
    reference = ref[:, :, None, :]
    a, pa = _mean(state, land.section, value, reference, centers, width, quadrature)
    b, pb = _mean(state, shell.section, value, reference, centers - offset, adjacent, quadrature)
    c, pc = _mean(state, shell.section, value, reference, centers + offset, adjacent, quadrature)
    b = (b + c) / 2
    scale = np.maximum.reduce((pa, pb, pc))
    if not by_land:
        a = a.mean(axis=1, keepdims=True)
        b = b.mean(axis=1, keepdims=True)
        scale = scale.max(axis=1, keepdims=True)
    fraction = width / land.period
    total = a * fraction + b * (1 - fraction)
    copies = model.repeats if by_land else land.count
    length = land.period * copies * pos.radius[:, None]
    seam = length * fraction * a
    panel = length * (1 - fraction) * b
    # Avoid interpreting near cancellation, e.g. a pure bending load, as
    # a very large pickup. The underlying signed forces are always retained.
    zero = np.sqrt(np.finfo(float).eps) * scale
    valid = abs(b) > zero
    share_valid = abs(total) > zero
    ratio = np.divide(a, b, where=valid, out=np.full_like(a, np.nan))
    share = np.divide(a * fraction, total, where=share_valid, out=np.full_like(a, np.nan))
    rows = []
    for i, j in np.ndindex(a.shape):
        flags = []
        if not valid[i, j]:
            flags.append("acreage_mean_near_zero")
        if not share_valid[i, j]:
            flags.append("ring_mean_near_zero" if not by_land else "patch_mean_near_zero")
        rows.append(
            (
                state.case.name,
                part,
                side,
                u[i],
                pos.x[i],
                pos.radius[i],
                j if by_land else None,
                float(centers[j]) if by_land else None,
                copies,
                fraction[i, 0],
                a[i, j],
                b[i, j],
                seam[i, j],
                panel[i, j],
                ratio[i, j] if valid[i, j] else None,
                share[i, j] if share_valid[i, j] else None,
                flags,
            )
        )
    return pl.DataFrame(
        rows,
        orient="row",
        schema={
            "case": pl.String,
            "part": pl.String,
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
