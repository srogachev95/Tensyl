"""Read the common-solver archive. Count every failure in its original set."""

from collections import Counter
from itertools import product
from random import Random
from statistics import median, quantiles

from .review import key, rows


def check_set(data, expected):
    if Counter(map(key, data)) != Counter(expected):
        raise ValueError("Missing, duplicate or unexpected drawing in the comparison.")


def summary(data, expected):
    check_set(data, expected)
    ok = [r for r in data if "error_pct" in r]
    return dict(
        drawings=len(data),
        unresolved=len(data) - len(ok),
        worst_pct=max((abs(r["error_pct"]) for r in ok), default=None),
        loads=sum(abs(r["error_pct"]) <= 0.1 for r in ok),
        shapes=sum(r["radial_mac"] >= 0.99 for r in ok),
    )


def read(name):
    return rows(f"common/{name}")


def group_summary(expected):
    original = rows("reflection/groups")
    check_set(original, expected)
    failed = [key(r) for r in original if "diagnostic" in r]
    retries = rows("reflection/blocks")
    check_set(retries, failed)
    data = [r for r in original if "diagnostic" not in r] + retries
    check_set(data, expected)
    for r in data:
        for k, n in enumerate(r["split_counts"]):
            phase = r["phases"][k]
            if phase["phase"] != k or phase["real"] != (1, 2, 2, 1)[k] * n:
                raise ValueError("The reference and common phase counts differ.")
            if len(phase["kip"]) != n + 1 or not phase["kip"][-1] > r["gap_kip"]:
                raise ValueError("Missing separated mode beyond the gap.")
            if n and not phase["kip"][-2] < r["gap_kip"]:
                raise ValueError("Incomplete group below the gap.")
    return dict(
        retried=len(retries),
        passed=sum(r["min_squared_cosine"] >= 0.99 for r in data),
        least=min(r["min_squared_cosine"] for r in data),
        worst_error=max(p["error"] for r in data for p in r["phases"]),
        real_modes=sorted(set(r["multiplicity"] for r in data)),
    )


def timings(archive="common"):
    timing = rows(f"{archive}/timing")[1:]
    names = ("common", "split6", "split8")
    if archive in ("reflection", "separated", "circle/nominal"):
        names += ("reflect",)
    for name, side in product(names, ("inward", "outward")):
        group = sorted(
            (r for r in timing if (r["name"], r["side"]) == (name, side)),
            key=lambda r: r["repeat"],
        )
        if [r["repeat"] for r in group] != list(range(-1, 21)):
            raise ValueError("Incomplete warm or cold run.")
        cold = group[0]
        warm = [r["total_s"] for r in group[2:]]
        reference = next(
            r["split_kip"] for r in read("common") if key(r) == (side, 1, 4.0, 0.325, 0.0)
        )
        unresolved = sum(r["status"] != "predicted" for r in group)
        yield (
            (name, side),
            dict(
                median_s=median(warm),
                p95_s=quantiles(warm, n=100, method="inclusive")[94],
                cold_s=cold["total_s"],
                cold_bytes=cold["process_peak_bytes"],
                unresolved=unresolved,
                error_ppm=None if unresolved else 1e6 * abs(cold["kip"] / reference - 1),
                warm=warm,
            ),
        )


def paired(a, b):
    """Resample whole passes together. Each method has one time in each pass."""
    if a["unresolved"] or b["unresolved"]:
        return None
    rng = Random(20261225)
    pairs = list(zip(a["warm"], b["warm"], strict=True))
    ratios = []
    for _ in range(10000):
        x, y = zip(*rng.choices(pairs, k=len(pairs)), strict=True)
        ratios.append(median(x) / median(y))
    limits = quantiles(ratios, n=40, method="inclusive")
    return a["median_s"] / b["median_s"], limits[0], limits[-1]


def selected_errors(trials, references):
    """Read every order-24 miss, including trials that never found a replacement."""
    expected = {
        key(r)
        for r in rows("peer/sweep")
        if r["name"] == "F24L6P7R0.25" and abs(r["error_pct"]) > 0.1
    }
    affected = [r for r in trials if key(r) in expected]
    check_set(affected, expected)
    loads = {key(r): r["split_kip"] for r in references}
    for r in affected:
        if r["selected"] is None:
            yield key(r), r["reason"], None
            continue
        answer = r["history"][-1]
        if answer["name"] != r["selected"] or len(answer["tests"]) != 2:
            raise ValueError("A selection needs both larger comparisons.")
        if not all(t["passed"] and t["pickup_error"] <= 0.005 for t in answer["tests"]):
            raise ValueError("A failed comparison cannot select the field.")
        yield key(r), r["selected"], 100 * (1000 * answer["factor"] / loads[key(r)] - 1)


def score():
    expected = {
        key(r)
        for suite in ("holdout", "matrix")
        for r in rows(suite)
        if r["name"] == "split10" and not r["uniform"]
    }
    if len(expected) != 70:
        raise ValueError("Check the original drawing lists.")
    data = read("common")
    print("common", summary(data, expected))
    print("common groups", group_summary(expected))
    for name in ("split10", "split12", "wider48"):
        trial = [r for r in read("references") if r["name"] == name]
        print(name, summary(trial, expected))
    comparing = [r for r in data if "split_pickup" in r]
    print(
        "largest relative pickup change",
        max(abs(r["pickup"] / r["split_pickup"] - 1) for r in comparing),
    )
    print("largest start error (kip)", max(abs(r["start_kip"] - 1000) for r in comparing))
    misses = [r for r in data if abs(r["section_kip"] + 1000) > 0.001]
    repeats = [r for r in read("refine") if r["elements"] == 48]
    check_set(repeats, map(key, misses))
    print(
        "section misses",
        len(misses),
        "largest error at 48 (kip)",
        max((abs(r["section_kip"] + 1000) for r in repeats), default=0),
    )
    for r in read("checks"):
        print(r["side"], r["gauge"], r["status"], r["factor"], r["next_mesh"])
    for drawing, selected, error in selected_errors(read("selection"), data):
        print(drawing, selected, "difference (%)", error)
    costs = dict(timings())
    for (name, side), stats in costs.items():
        print(name, side, {k: v for k, v in stats.items() if k != "warm"})
        if name != "common":
            print("common / split", paired(costs["common", side], stats))


if __name__ == "__main__":
    score()
