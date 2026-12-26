"""Challenge each lengthwise result at fixed order, mesh and physical drawing."""

import sys
from collections import Counter
from dataclasses import asdict
from time import perf_counter

from tensyl import Accuracy, Peak, Probe
from tensyl.shells.analysis.linear_selection import select

from .integration import INCREMENT, Case, Fit, drawing, emit
from .length import drawings
from .review import key, rows
from .symmetry import PAIRED


def trial(case, fit=PAIRED, *, peaks=False):
    start = perf_counter()
    probes = {
        "land": Probe("wall", "N11", u=0.5, theta=0.0, region="land"),
        "panel": Probe("wall", "N11", u=0.5, theta=0.4, region="acreage"),
    }
    if peaks:
        for region in ("land", "acreage"):
            probes[f"minimum_{region}"] = Peak("wall", "N11", region=region, criterion="min")
    choice = select(
        drawing(case),
        INCREMENT,
        start=24,
        fit=fit,
        max_splits=4,
        max_degree=11,
        max_solves=48,
        accuracy=Accuracy(max_order=48, stability=0.001, output=0.005, force=1e-6, guard=1),
        section=("wall", 0.5),
        probes=probes,
    )
    selected = choice.accepted
    return dict(
        **asdict(case),
        reason=choice.reason,
        next_trial=choice.next_trial,
        factor=choice.factor,
        selected=next((i for i, row in enumerate(choice.history) if row is selected), None),
        history=choice.history,
        total_s=perf_counter() - start,
    )


def audit(records):
    prior = {key(r): r for r in rows("mirror/length")}
    if len(records) != 70 or len(prior) != 70 or set(map(key, records)) != set(prior):
        raise ValueError("Require all 70 development drawings exactly once.")
    failures = Counter()
    stops = Counter()
    degrees = Counter()
    changes, differences = [], []
    for record in records:
        history = record["history"]
        for row in history:
            if "candidate" in row and (
                not row["candidate"]["passed"] or not row.get("previous", {}).get("passed", True)
            ):
                failures[row["axis"]] += 1
        if record["factor"] is None:
            if record["selected"] is not None or record["reason"] == "compared":
                raise ValueError("An unresolved drawing cannot select a field.")
            stops[record["reason"]] += 1
            continue
        winner = history[record["selected"]]
        if not (
            winner["axis"] == "mesh"
            and winner["factor"] == record["factor"]
            and winner["meridian"]["passed"]
            and winner["angular"]["passed"]
            and record["reason"] == "compared"
            and record["next_trial"] is None
        ):
            raise ValueError("Check the selected field and both mesh comparisons.")
        p, q = winner["fit"]["stock"], winner["fit"]["panel"]
        degrees[f"{p}/{q}"] += 1
        expected = [
            ("stock", p + 1, q, 1.0),
            ("stock", p + 2, q, 1.0),
            ("panel", p, q + 1, 1.0),
            ("panel", p, q + 2, 1.0),
            ("both", p + 2, q + 2, 1.0),
            ("shorter", p, q, 0.75),
            ("longer", p, q, 1.25),
        ]
        for r, (axis, stock, panel, scale) in zip(history[-7:], expected, strict=True):
            fit = r["fit"]
            if not (
                (r["axis"], fit["stock"], fit["panel"]) == (axis, stock, panel)
                and all(fit[k] == scale * winner["fit"][k] for k in ("cap", "reach"))
                and r["elements"] == winner["elements"]
                and r["order"] == winner["order"]
                and r["candidate"]["passed"]
                and r["section"]["force_error"] <= 1e-6
                and set(r["candidate"]["outputs"]) == {"land", "panel"}
                and [f["phase"] for f in r["families"]] == [0, 1, 2, 3]
                and (axis != "stock" or stock != p + 2 or r["previous"]["passed"])
                and (axis != "panel" or panel != q + 2 or r["previous"]["passed"])
            ):
                raise ValueError("Missing independent local comparison.")
            changes.append(abs(winner["factor"] / r["factor"] - 1))
        differences.append(abs(winner["factor"] / prior[key(record)]["factor"] - 1))
    return dict(
        degrees=degrees,
        stops=stops,
        failed_tests=failures,
        solves=sum(sum(not r["reused"] for r in rec["history"]) for rec in records),
        max_change=max(changes, default=None),
        max_difference=max(differences, default=None),
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["audit"]:
        emit(**audit(rows("fold/polynomials")))
    elif sys.argv[1:] == ["peaks"]:
        for case in (Case("outward"), Case("inward"), Case("outward", 2, 8.0, 0.18, 1)):
            emit(**trial(case, peaks=True))
    elif sys.argv[1:] == ["cubic"]:
        for case in (
            Case("outward"),
            Case("inward"),
            Case("inward", 2, 8.0, 0.18, 1),
            Case("outward", 2, 8.0, 0.18, 1),
        ):
            emit(**trial(case, Fit(stock=3, panel=3, reflect=True)))
    else:
        cases = drawings() + drawings(remaining=True)
        begin, step = map(int, sys.argv[1:]) if sys.argv[1:] else (0, 1)
        for case in cases[begin::step]:
            emit(**trial(case))
