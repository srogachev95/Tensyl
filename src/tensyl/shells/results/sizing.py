"""Preliminary sizing decisions on a fixed meridian mesh.

Differences between solved bases are empirical indicators. They cannot
bound error shared by both bases or qualify a particular wall model.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

    from tensyl.shells.analysis.accuracy import Accuracy
    from tensyl.shells.system._angular import Angular

# Engineering screening hypothesis from the sizing pilot. Require numerical
# movement below one fifth of the gap on either side of a sizing decision.
# This is neither a statistical confidence interval nor a shell knockdown.
ALLOWANCE = 5.0

_ACTIONS = {
    "settled": "Use within the tested range.",
    "unchecked": "Compare a wider solution.",
    "equilibrium": "Check equilibrium and correction work.",
    "fresh_warning": "Inspect the governing station on a wider basis.",
    "changing": "Refine the requested quantity.",
    "sampling": "Increase reporting density.",
    "peak_switch": "Compare both governing locations.",
    "edge_transition": "Inspect the physical transition separately.",
    "solver_limit": "Check the last successful equilibrium.",
    "missing": "Check the requested feature or load path.",
    "search_limit": "Widen the equilibrium and mode searches.",
    "fixed_prestress": "Repeat with a wider prestress basis.",
    "tested_limit": "Inspect the tested range before selecting a design.",
    "incomplete_path": "Inspect the last stable step and the branch.",
}


def label(value: float | None, reason: str):
    """Keep the value, decision eligibility and limitation separate."""
    usable = value is not None and np.isfinite(value)
    quality = ("settled" if reason == "settled" else "estimate") if usable else "unavailable"
    return dict(quality=quality, reason=reason, action=_ACTIONS[reason])


def in_transition(space: Angular, theta: float) -> bool:
    if not space.knots:
        return False
    distance = (theta - np.asarray(space.knots) + space.period / 2) % space.period
    return bool(np.min(abs(distance - space.period / 2)) <= space.rounding + 1e-12)


def balanced(row: Mapping[str, Any], limits: Accuracy) -> bool:
    """Keep the full residual test for ordinary Fourier and the work test for both."""
    return row.get("balance", row["force"]) <= limits.force and row["work"] <= limits.work


def pair_reason(row: Mapping[str, Any], prior: Mapping[str, Any] | None, limits: Accuracy) -> str:
    """Assess actual equilibrium growth, independent of a requested reading."""
    if not balanced(row, limits):
        return "equilibrium"
    if prior is None or not set(prior["orders"]) < set(row["orders"]):
        return "unchecked"
    prediction = row["predicted"]
    before = prior["predicted"]
    if prediction["ratio"] > limits.motion and (
        prediction["index"] not in (before["index"], *before.get("tied_indices", ()))
        or prediction["ratio"] > before["ratio"]
    ):
        return "fresh_warning"
    if row["force"] > limits.force and (
        row["force"] > prior["force"]
        or prior["work_order"] is not None
        and prior["work_order"] not in row["orders"]
    ):
        return "fresh_warning"
    return "settled"


def compare(
    value: float,
    old: float | None,
    relative: float,
    absolute: float,
    common: str,
    *,
    edge: bool = False,
    sampling: float = 0.0,
    switched: bool = False,
    cross_change: float = 0.0,
):
    """Compare two signed readings at matching physical stations.

    cross_change includes both peak sites. sampling measures the independent
    change from increasing the density of reporting points on the fine field.
    """
    scale = max(abs(value), abs(old) if old is not None else 0.0)
    tol = absolute + relative * scale
    change = None if old is None else abs(value - old)
    reason = common
    if not np.isfinite(value) or (old is not None and not np.isfinite(old)):
        reason = "missing"
    elif reason == "settled":
        if old is None:
            reason = "unchecked"
        elif switched:
            reason = "peak_switch"
        elif not np.isfinite(sampling) or sampling > tol:
            reason = "sampling"
        elif change is not None and max(change, cross_change) > tol:
            reason = "changing"
    numerical = reason
    if edge:
        reason = "edge_transition"
    status = {"settled": "resolved", "unchecked": "equilibrium"}.get(reason, reason)
    return dict(
        estimate=value,
        previous=old,
        change=change,
        scale=scale,
        tolerance=tol,
        relative_change=None if change is None else change / scale if scale else 0.0,
        status=status,
        numerical=numerical,
        edge_transition=edge,
        sampling_change=sampling,
        cross_change=cross_change,
        **label(value, reason),
    )


def service_decision(
    row: Mapping[str, Any], name: str, sign: float, target: float, relative: float
):
    """Test the limit independently of the requested precision of the value."""
    value = row.get(name)
    if value is None or not np.isfinite(value):
        return "pending"
    gap = sign * (value - target)
    if name == "mass" or name + ".quality" not in row:
        # Exact mass or a uniform axisymmetric solve with no angular truncation.
        if name != "mass" and (
            not row.get("converged") or row.get("equilibrium_orders", [0]) != [0]
        ):
            return "pending"
        return "pass" if gap > 0 else "fail" if gap < 0 else "pending"
    previous = row.get(name + ".previous")
    if row.get(name + ".reason") not in ("settled", "changing") or previous is None:
        return "pending"
    change = max(abs(value - previous), row[name + ".cross_change"], row[name + ".sampling_change"])
    tolerance = row[name + ".absolute"] + relative * max(abs(value), abs(previous), abs(target))
    if (
        not np.isfinite(change)
        or change > tolerance
        or abs(gap) <= ALLOWANCE * change
        or gap * sign * (previous - target) <= 0
    ):
        return "pending"
    return "pass" if gap > 0 else "fail"


def separation(
    current: tuple[float, float], previous: tuple[float, float], absolute: float, relative: float
):
    """Use matched objective changes so common shifts cannot cancel."""
    x, y = current
    a, b = previous
    gap = y - x
    before = b - a
    movement = abs(x - a) + abs(y - b)
    threshold = absolute + ALLOWANCE * movement
    stable = abs(gap - before) <= absolute + relative * max(abs(x), abs(y))
    return stable, stable and before * gap > 0 and abs(gap) > threshold, threshold
