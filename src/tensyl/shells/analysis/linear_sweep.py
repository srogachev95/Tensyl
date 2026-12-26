"""Share an automatic linear compression search across proportional load pairs.

For one prepared drawing, K q = f and G(q) are linear in the increment.
Multiplying the pair by a positive ratio multiplies q and G by that ratio.
Divide both bounds of the first multiplier by the same ratio. Restrict
readings and comparisons to those with the same scaling.
"""

from dataclasses import dataclass

import numpy as np

from tensyl.shells.analysis.linear_selection import Selection, select
from tensyl.shells.drawing.loads import Case
from tensyl.shells.results.probe import DISPLACEMENT, RESULTANT, Probe
from tensyl.shells.system import families


@dataclass(frozen=True, slots=True)
class Reading:
    """The interval describes the selected discrete pencil under this load."""

    case: Case
    reason: str
    factor: float | None = None
    interval: tuple[float, float] | None = None
    values: dict[str, float] | None = None
    total: float | None = None
    start: float | None = None
    support: float | None = None
    pickup: float | None = None


@dataclass(frozen=True, slots=True)
class Sweep:
    """Only the reference load was solved. Keep all its attempted fields."""

    reference: Selection
    readings: tuple[Reading, ...]


def _reading(case, scale, selection):
    row = selection.accepted
    if row is None:
        return Reading(case, selection.reason)
    a, b = row["interval"]
    interval = a / scale, b / scale
    factor = row["factor"] / scale
    section = row["section"]
    total, start, support = (section[k] * scale for k in ("total", "start", "support"))
    values = {name: v * scale for name, v in row["values"].items()}
    if (
        not np.isfinite([*interval, factor, total, start, support, *values.values()]).all()
        or min(*interval, factor) <= 0
    ):
        return Reading(case, "nonfinite_scaling")
    return Reading(
        case, selection.reason, factor, interval, values, total, start, support, section["pickup"]
    )


def compression(
    base,
    cases,
    *,
    section,
    probes,
    fit,
    accuracy,
    start,
    max_degree,
    max_splits,
    max_solves,
    band_limit=families.DIRECT_LIMIT,
):
    """Compare loads on one drawing with relative tests on signed linear probes.

    Use a separate call for every drawing, restraint or fit. The first
    case supplies the increment. Preserve order and duplicates. There
    is no cache across calls and no scaling of nonlinear load histories.
    """
    cases = tuple(cases)
    if not cases or section is None:
        raise ValueError("Supply a compression case and a section for balance.")
    if any(
        type(case) is not Case
        or not case.axial_force < 0
        or case != Case(case.name, axial_force=case.axial_force, caps=cases[0].caps)
        for case in cases
    ):
        raise ValueError("Use only compressive axial pairs with the same end conditions.")
    if any(
        type(probe) is not Probe or probe.quantity not in (*DISPLACEMENT, *RESULTANT)
        for probe in probes.values()
    ):
        raise ValueError("Use fixed displacement or resultant probes for proportional scaling.")
    ratios = [case.axial_force / cases[0].axial_force for case in cases]
    if not all(0 < x < np.inf for x in ratios):
        raise ValueError("Supply finite positive ratios to the first load.")
    result = select(
        base,
        cases[0],
        section=section,
        probes=probes,
        fit=fit,
        accuracy=accuracy,
        start=start,
        max_degree=max_degree,
        max_splits=max_splits,
        max_solves=max_solves,
        band_limit=band_limit,
    )
    return Sweep(result, tuple(_reading(c, r, result) for c, r in zip(cases, ratios, strict=True)))
