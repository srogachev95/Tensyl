"""Reject incomplete runs and compare each candidate with the same reference."""

import sys
from collections import Counter
from dataclasses import asdict
from math import acos, cos, isfinite, pi
from statistics import median, quantiles

from .assembly import FIT, GAPS, ORDERS, methods
from .circle_score import decision
from .review import rows


def _circle(row, ref, common):
    for sample in (ref, row):
        n = sample["real"]
        if not n or n != ref["real"] or sample["gap_kip"] != GAPS[ref["drawing"]]:
            raise ValueError("Inconsistent full-circle mode count or gap.")
        for key in ("common_kip", "split_kip"):
            loads = sample[key]
            if len(loads) != n + 1 or not loads[-2] < sample["gap_kip"] < loads[-1]:
                raise ValueError("Missing full-circle witness.")
    # Split trials and the reference share the same intermediate common space.
    # Bound the angle between their subspaces by the sum of the two angles.
    angle = acos(min(1.0, ref["min_squared_cosine"] ** 0.5))
    motion = ref["common_motion"]
    if not common:
        angle += acos(min(1.0, row["min_squared_cosine"] ** 0.5))
        motion = row["split_motion"]
    error = max(abs(a / b - 1) for a, b in zip(motion, ref["split_motion"], strict=True))
    return ref["split_kip"][0], cos(min(angle, pi / 2)) ** 2, error


def _readings(r, ref, load):
    if "diagnostic" in r:
        return False
    if not (
        r["total_s"] > 0
        and isfinite(r["total_s"])
        and abs(r["kip"] / load - 1) <= 0.001
        and abs(r["section_kip"] + 1000) <= 0.001
        and abs(r["shortening"] / ref["shortening"] - 1) <= 0.005
        and 0 <= r["balance"] <= 1e-7
    ):
        return False
    if (r["drawing"] in GAPS or r["name"] == "common") and not (
        0 < r["lower_kip"] < r["kip"] and 0 <= r["residual"] <= 1e-7
    ):
        return False
    if r["drawing"] in GAPS:
        return (
            r["elements"] == 24
            and r["angle"] == 0
            and max(abs(a / b - 1) for a, b in zip(r["land_kip"], ref["land_kip"], strict=True))
            <= 0.005
        )
    if abs(r["pickup"] / ref["pickup"] - 1) > 0.005:
        return False
    if r["name"] == "common":
        return (
            r["status"] == "predicted"
            and r["pressure"] == 0
            and r["axial_kip"] == -1000
            and abs(r["start_kip"] - 1000) <= 0.001
            and abs(r["support_kip"]) <= 0.001
            and sorted(f["phase"] for f in r["families"]) == list(range(4))
        )
    return (
        0 <= r["eigen_residual"] <= 1e-7
        and abs(r["reaction_kip"] - 1000) <= 0.001
        and len(r["families"]) == 4
    )


def summary(drawing, trials, checks):
    expected = methods(drawing)
    if any(row["drawing"] != drawing for row in (*trials, *checks)):
        raise ValueError("Mixed drawings.")
    if Counter((r["name"], r["repeat"]) for r in trials) != Counter(
        (name, i) for name in expected for i in range(-1, 21)
    ):
        raise ValueError("Missing or duplicate timing trial.")
    circle = drawing in GAPS
    if Counter(r["name"] for r in checks) != Counter(
        name for name in expected if not circle or name != "common"
    ):
        raise ValueError("Missing or duplicate group comparison.")
    groups = {r["name"]: r for r in checks}
    reference = groups["split8x20"]
    if "diagnostic" in reference:
        raise ValueError("Unresolved reference.")
    ref = (
        next(r for r in trials if r["name"] == "split8x20" and r["repeat"] == -1)
        if circle
        else reference["reference"]
    )
    stats = {}
    if "diagnostic" in ref:
        raise ValueError("Missing reference force readings.")
    for name, method in expected.items():
        common = name == "common"
        match = reference if circle and common else groups[name]
        sample = sorted((r for r in trials if r["name"] == name), key=lambda r: r["repeat"])
        code = method if common else list(method)
        if any(r["method"] != code for r in sample):
            raise ValueError("Different timed method.")
        if common and any(r["fit"] != dict(asdict(FIT), details=[]) for r in sample):
            raise ValueError("Different timed enrichment.")
        if circle:
            if match["order"] != ORDERS[drawing] or match["degrees"] != list(
                expected[match["name"]]
            ):
                raise ValueError("Different full-circle trial.")
        elif match["method"] != code:
            raise ValueError("Different nominal trial.")
        cosine = motion = None
        load = reference["split_kip"][0] if circle else ref["kip"]
        if "diagnostic" not in match:
            if circle:
                load, cosine, motion = _circle(match, reference, common)
            else:
                if (
                    match["split_counts"] != reference["split_counts"]
                    or match["gap_kip"] != reference["gap_kip"]
                ):
                    raise ValueError("Different nominal mode groups.")
                cosine = match["min_squared_cosine"]
        failures = sum(not _readings(r, ref, load) for r in sample)
        warm = [r["total_s"] for r in sample[2:]]
        cold = sample[0]
        stats[name] = dict(
            passed=not failures
            and cosine is not None
            and 0.99 <= cosine <= 1 + 1e-12
            and (not circle or motion <= 0.005),
            unresolved=failures,
            cosine_lower=cosine,
            motion_error=motion,
            error_ppm=None if "diagnostic" in cold else 1e6 * abs(cold["kip"] / load - 1),
            cold_s=cold["total_s"],
            cold_bytes=cold["process_peak_bytes"],
            warm=warm,
            median_s=median(warm),
            p95_s=quantiles(warm, n=100, method="inclusive")[94],
        )
    return stats


def results(suite="assembly"):
    timing = rows(f"{suite}/timing")[1:]
    checks = rows(f"{suite}/groups")
    if {r["drawing"] for r in timing + checks} != set(ORDERS):
        raise ValueError("Unexpected drawing set.")
    for drawing in ORDERS:
        yield (
            drawing,
            summary(
                drawing,
                [r for r in timing if r["drawing"] == drawing],
                [r for r in checks if r["drawing"] == drawing],
            ),
        )


if __name__ == "__main__":
    for drawing, stats in results(*sys.argv[1:]):
        for name, row in stats.items():
            print(drawing, name, {k: v for k, v in row.items() if k != "warm"})
        print(drawing, decision(stats))
