"""Recompute the load and shape comparisons from the archived runs."""

import json
from itertools import combinations
from pathlib import Path
from statistics import median

ROOT = Path(__file__).parent / "results"


def rows(study):
    return [json.loads(line) for line in (ROOT / f"{study}.jsonl").read_text().splitlines()]


def key(r):
    return tuple(r[k] for k in ("side", "design", "width", "thickness", "eccentricity"))


def curve(data, name, side="inward"):
    return sorted(
        (
            r
            for r in data
            if r["name"] == name
            and r["side"] == side
            and r["design"] == 1
            and r["width"] == 4
            and not r["uniform"]
            and not r["eccentricity"]
            and r.get("status") != "refine"
        ),
        key=lambda r: r["thickness"],
    )


def collect():
    """Use the last reported state, including a termination or unresolved status."""
    samples = {}
    for label, methods in [
        (
            "matrix",
            (
                "plain24",
                "plain48",
                "fixed24",
                "fixed36",
                "fixed48",
                "sharp48",
                "split8",
                "edge",
                "hybrid",
                "wave",
            ),
        ),
        ("choices", ("grow",)),
        ("audit", ("split6", "two", "fixed96")),
        ("reuse", ("edge30", "edge36", "grow")),
    ]:
        for r in rows(label):
            if r["uniform"] or r["name"] not in methods or r.get("status") == "refine":
                continue
            name = "grow5" if label == "reuse" and r["name"] == "grow" else r["name"]
            group = samples.setdefault(name, {})
            if key(r) in group or r.get("status") == "unresolved":
                raise ValueError(f"Repeated or unresolved {label} row {key(r)}")
            group[key(r)] = r
    return samples


def compare_matched(data):
    frozen = data["edge36"]
    plain = data["fixed48"]
    baseline = data["fixed96"]
    print(
        "Closer to split 10/28 at the same size:",
        sum(abs(frozen[k]["error_pct"]) < abs(plain[k]["error_pct"]) for k in frozen),
    )
    for group in (plain, frozen):
        diff = [100 * abs(r["kip"] / baseline[k]["kip"] - 1) for k, r in group.items()]
        print("Maximum gap to enriched 96", next(iter(group.values()))["name"], max(diff))


def held_out(training):
    groups = {}
    for r in rows("holdout"):
        if r.get("status") == "refine":
            continue
        g = groups.setdefault(r["name"], {})
        if key(r) in training or key(r) in g:
            raise ValueError("Repeated holdout.")
        g[key(r)] = r
    print("Held out, method  n  median-%  max-%  within-0.1%  MAC>=0.99")
    for name, group in groups.items():
        if len(group) != 24 or group.keys() != groups["split10"].keys():
            raise ValueError("Missing holdout.")
        diff = [abs(r["error_pct"]) for r in group.values()]
        print(
            name,
            len(group),
            f"{median(diff):.6f} {max(diff):.6f}",
            sum(d <= 0.1 for d in diff),
            sum(r["radial_mac"] >= 0.99 for r in group.values()),
        )
    compare_matched(groups)


def check():
    data = collect()
    refs = {key(r): r for r in rows("matrix") if r["name"] == "split10" and not r["uniform"]}
    if len(refs) != 46:
        raise ValueError("Incomplete comparison set.")
    print("method  n  median-%  max-%  within-0.1%  same-phase  MAC>=0.99  median-M22-%  ranks/30")
    for name, group in data.items():
        expected = {k for k in refs if name != "wave" or (k[1:3] == (1, 4) and k[-1] == 0)}
        if group.keys() != expected:
            raise ValueError(f"Missing or extra drawings for {name}.")
        diff = [100 * abs(r["kip"] / refs[k]["kip"] - 1) for k, r in group.items()]
        phase = sum(r["phase"] == refs[k]["phase"] for k, r in group.items())
        mac = sum(r["radial_mac"] >= 0.99 for r in group.values())
        moment = median(r["m22_rel"] for r in group.values())
        ranks = 0
        for side in ("inward", "outward"):
            gauges = [(side, 1, 4, g, 0) for g in (0.2, 0.25, 0.3, 0.325, 0.35, 0.4)]
            for a, b in combinations(gauges, 2):
                ranks += (group[a]["kip"] - group[b]["kip"]) * (refs[a]["kip"] - refs[b]["kip"]) > 0
        print(
            name,
            len(group),
            f"{median(diff):.6f} {max(diff):.6f}",
            sum(d <= 0.1 for d in diff),
            phase,
            mac,
            f"{100 * moment:.6f}",
            ranks,
        )
    compare_matched(data)
    held_out(refs)
    for r in rows("production"):
        nominal = (r["side"], 1, 4, 0.325, 0)
        common = data[r["kind"] + str(r["order"])][nominal]
        if abs(common["kip"] - r["kip"]) > 0.001:
            raise ValueError(f"Production disagreement {r}")
    for label in (
        "matrix",
        "push",
        "audit",
        "choices",
        "reuse",
        "local",
        "holdout",
        "wide",
        "axial",
    ):
        raw = rows(label)
        failures = [r for r in raw if r.get("status") == "unresolved"]
        for r in raw:
            if r.get("status") == "unresolved":
                continue
            if (
                abs(r["reaction_kip"] - 1000) > 1e-4
                or r["balance"] > 1e-7
                or r["eigen_residual"] > 1e-5
            ):
                raise ValueError(f"Balance or mode failure in {label}.")
        print(label, len(raw), "rows,", len(failures), "unresolved")
        for r in failures:
            print(" ", r["name"], r["diagnostic"])
    for label in ("speed", "repeat"):
        for r in rows(label)[1:]:
            if len(r["warm_s"]) != 5 or median(r["warm_s"]) != r["median_s"]:
                raise ValueError("Missing or inconsistent timed trials.")
            nominal = (r["side"], 1, 4, 0.325, 0)
            if abs(r["kip"] - data[r["name"]][nominal]["kip"]) > 1e-4:
                raise ValueError("Timed trial differs from the sweep.")
            print(r["name"], r["side"], f"{1000 * r['median_s']:.1f} ms")


if __name__ == "__main__":
    check()
