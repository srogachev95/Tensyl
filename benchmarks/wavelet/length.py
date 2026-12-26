"""Repeat the two angular and two meridian changes with a signed section check."""

import sys
from dataclasses import asdict
from time import perf_counter

from tensyl import Accuracy, Probe
from tensyl.shells.analysis.linear_check import check

from .integration import INCREMENT, Case, cases, drawing, emit
from .review import key, rows
from .symmetry import PAIRED


def drawings(remaining=False):
    flagged = {key(r) for r in rows("assembly/windows") if r["reason"] == "meridian_unresolved"}
    matrix = cases("holdout") + cases("matrix")
    difficult = [c for c in matrix if key(asdict(c)) in flagged]
    if len(difficult) != 7 or len(set(difficult)) != 7:
        raise ValueError("Check the seven failed section integrals on the development drawings.")
    first = [Case("outward"), Case(), *difficult]
    if len(matrix) != 70 or len(set(matrix)) != 70 or not set(first) <= set(matrix):
        raise ValueError("Use the 70 distinct development drawings.")
    return [c for c in matrix if c not in first] if remaining else first


def refine(case, splits=4, *, auto_order=False):
    start = perf_counter()
    comparison = check(
        drawing(case),
        INCREMENT,
        start=24,
        fit=PAIRED,
        max_splits=splits,
        max_solves=3 * (splits + 1),
        auto_order=auto_order,
        accuracy=Accuracy(
            max_order=48 if auto_order else 36, stability=0.001, output=0.005, force=1e-6, guard=1
        ),
        section=("wall", 0.5),
        probes={
            "land": Probe("wall", "N11", u=0.5, theta=0.0, region="land"),
            "panel": Probe("wall", "N11", u=0.5, theta=0.4, region="acreage"),
        },
    )
    return dict(
        **asdict(case),
        reason=comparison.reason,
        next_mesh=comparison.next_mesh,
        factor=comparison.factor,
        history=comparison.history,
        total_s=perf_counter() - start,
    )


def audit():
    """Compare successful schedules once per drawing, retaining the earlier failed runs."""
    previous = [r for r in rows("assembly/length") if r["reason"] == "compared"]
    previous.extend(rows("assembly/retry"))
    old = {key(r): r for r in previous}
    current = rows("mirror/length")
    expected = {key(asdict(c)) for c in drawings() + drawings(remaining=True)}
    if not (
        len(previous) == len(current) == len(expected)
        and set(old) == set(map(key, current)) == expected
    ):
        raise ValueError("Supply one result per development drawing for each schedule.")
    loads, readings, errors = [], [], []
    for row in current:
        past = old[key(row)]["history"][-1]
        by_mesh = {(t["elements"], t["order"]): t for t in row["history"]}
        end = past["elements"], past["order"]
        if not (
            row["reason"] == "compared"
            and len(by_mesh) == len(row["history"])
            and max(by_mesh) == end
            and row["factor"] == by_mesh[end]["factor"]
        ):
            raise ValueError("Unresolved or inconsistent final mesh.")
        elements, order = end
        for mesh in (elements, elements // 2):
            if not by_mesh[mesh, order]["meridian"]["passed"]:
                raise ValueError("Missing lengthwise comparison.")
            for n in (order, order - 6):
                trial = by_mesh[mesh, n]
                if not (
                    trial["angular"]["passed"]
                    and trial["status"] == "predicted"
                    and sorted(f["phase"] for f in trial["families"]) == list(range(4))
                    and trial["section"]["force_error"] <= 1e-6
                ):
                    raise ValueError("Missing angular comparison, force check or phase.")
        new = by_mesh[end]
        loads.append(1000 * abs(new["factor"] - past["factor"]))
        errors.append(new["section"]["force_error"])
        readings.append(abs(new["section"]["pickup"] / past["section"]["pickup"] - 1))
        for name in ("land", "panel"):
            readings.append(abs(new["values"][name] / past["values"][name] - 1))
    return dict(
        drawings=len(current),
        previous=sum(len(r["history"]) for r in previous),
        automatic=sum(len(r["history"]) for r in current),
        max_load_change_kip=max(loads),
        max_reading_change=max(readings),
        max_force_error=max(errors),
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["audit"]:
        emit(**audit())
        sys.exit()
    if sys.argv[1:] == ["automatic"]:
        for case in drawings() + drawings(remaining=True):
            emit(**refine(case, auto_order=True))
        sys.exit()
    if sys.argv[1:] == ["retry"]:
        for row in rows("assembly/length"):
            if row["reason"] != "compared":
                emit(**refine(Case(*key(row)), auto_order=True))
        sys.exit()
    if sys.argv[1:] not in ([], ["remaining"]):
        raise SystemExit("Use no argument for nine checks, or remaining for the other 61.")
    for case in drawings(bool(sys.argv[1:])):
        emit(**refine(case))
