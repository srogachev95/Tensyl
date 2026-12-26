"""Price the same first-load and force readings on two full-circle drawings."""

from collections import Counter
from math import acos, cos, isfinite, pi
from statistics import median, quantiles

from .review import rows
from .score import paired

METHODS = {"common": 18, "split4": [4, 10], "split5": [5, 12], "split6": [6, 14], "split8": [8, 20]}


def _pair(comparisons, order, degrees):
    (pair,) = (r for r in comparisons if r["order"] == order and r["degrees"] == degrees)
    if "diagnostic" in pair:
        raise ValueError(f"Unresolved full-circle comparison at {order}, {degrees}.")
    n = pair["real"]
    if not 0 <= pair["min_squared_cosine"] <= 1 + 1e-12:
        raise ValueError("Invalid subspace comparison.")
    for key in ("split_kip", "common_kip"):
        spectrum = pair[key]
        if not n or len(spectrum) != n + 1 or not spectrum[-2] < pair["gap_kip"] < spectrum[-1]:
            raise ValueError("Missing group or witness above the full-circle gap.")
    return pair


def _qualification(comparisons, method):
    # Every split fit was compared with common order 24. Bound its
    # angle to split 8/20 by adding the two angles through that space.
    reference = _pair(comparisons, 24, [8, 20])
    if method == "common":
        sample = _pair(comparisons, 18, [8, 20])
        motions = sample["common_motion"]
        cosine = sample["min_squared_cosine"]
    else:
        sample = _pair(comparisons, 24, METHODS[method])
        motions = sample["split_motion"]
        angles = sum(acos(min(1, r["min_squared_cosine"] ** 0.5)) for r in (sample, reference))
        cosine = cos(min(pi / 2, angles)) ** 2
    if sample["real"] != reference["real"] or sample["gap_kip"] != reference["gap_kip"]:
        raise ValueError("Mismatched full-circle mode groups.")
    error = max(abs(a / b - 1) for a, b in zip(motions, reference["split_motion"], strict=True))
    return reference["split_kip"][0], cosine, error


def summary(timing, comparisons):
    expected = Counter((name, i) for name in METHODS for i in range(-1, 21))
    if Counter((r["name"], r["repeat"]) for r in timing) != expected:
        raise ValueError("Incomplete or duplicate full-circle timing trial.")
    ref = next(r for r in timing if r["name"] == "split8" and r["repeat"] == -1)
    if "diagnostic" in ref:
        raise ValueError("Missing split 8/20 force readings.")
    if any(r["drawing"] != ref["drawing"] for r in (*timing, *comparisons)):
        raise ValueError("Different drawings in the same comparison.")
    stats = {}
    for name, method in METHODS.items():
        runs = sorted((r for r in timing if r["name"] == name), key=lambda r: r["repeat"])
        load, cosine, motion = _qualification(comparisons, name)
        if any(r["method"] != method or r["elements"] != 24 or r["angle"] != 0 for r in runs):
            raise ValueError("The timed and checked drawings differ.")
        failed = sum(
            "diagnostic" in r
            or not (
                0 < r["lower_kip"] < r["kip"]
                and 0 <= r["residual"] <= 1e-7
                and 0 <= r["balance"] <= 1e-7
                and r["total_s"] > 0
                and isfinite(r["total_s"])
                and abs(r["kip"] / load - 1) <= 0.001
                and abs(r["section_kip"] + 1000) <= 0.001
                and abs(r["shortening"] / ref["shortening"] - 1) <= 0.005
                and max(abs(a / b - 1) for a, b in zip(r["land_kip"], ref["land_kip"], strict=True))
                <= 0.005
            )
            for r in runs
        )
        warm = [r["total_s"] for r in runs[2:]]
        cold = runs[0]
        stats[name] = dict(
            warm=warm,
            median_s=median(warm),
            p95_s=quantiles(warm, n=100, method="inclusive")[94],
            cold_s=cold["total_s"],
            cold_bytes=cold["process_peak_bytes"],
            cosine_lower=cosine,
            motion_error=motion,
            error_ppm=None if failed else abs(cold["kip"] / load - 1) * 1e6,
            unresolved=failed,
            passed=not failed and cosine >= 0.99 and motion <= 0.005,
        )
    return stats


def results():
    records = rows("circle/timing")[1:]
    groups = rows("circle/groups") + rows("circle/cheaper")
    for drawing in ("single", "altered"):
        yield (
            drawing,
            summary(
                [r for r in records if r["drawing"] == drawing],
                [r for r in groups if r["drawing"] == drawing],
            ),
        )


def decision(stats):
    if not stats["common"]["passed"]:
        return None
    eligible = [k for k, r in stats.items() if k.startswith("split") and r["passed"]]
    if not eligible:
        return None
    best = min(eligible, key=lambda k: stats[k]["median_s"])
    ratio, low, high = paired(stats["common"], stats[best])
    return dict(best=best, ratio=ratio, low=low, high=high, win=ratio <= 0.9 and high < 1)


if __name__ == "__main__":
    for drawing, stats in results():
        for name, r in stats.items():
            print(drawing, name, {k: v for k, v in r.items() if k != "warm"})
        print(drawing, decision(stats))
