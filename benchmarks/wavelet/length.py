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


if __name__ == "__main__":
    if sys.argv[1:] == ["retry"]:
        for row in rows("assembly/length"):
            if row["reason"] != "compared":
                emit(**refine(Case(*key(row)), auto_order=True))
        sys.exit()
    if sys.argv[1:] not in ([], ["remaining"]):
        raise SystemExit("Use no argument for nine checks, or remaining for the other 61.")
    for case in drawings(bool(sys.argv[1:])):
        emit(**refine(case))
