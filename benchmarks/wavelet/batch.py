"""Compare shared and separate searches on identical compression pairs."""

from dataclasses import asdict, replace
from resource import RUSAGE_SELF, getrusage
from time import perf_counter

import numpy as np

from tensyl import Accuracy, Probe
from tensyl.shells.analysis.linear_sweep import compression

from .integration import INCREMENT, Case, drawing, emit
from .symmetry import PAIRED

CASES = tuple(
    replace(INCREMENT, name=f"{p} kip", axial_force=-p * 1000.0) for p in (1000, 2000, 2680, 3000)
)
OPTIONS = dict(
    start=24,
    fit=PAIRED,
    max_splits=4,
    max_degree=11,
    max_solves=48,
    accuracy=Accuracy(max_order=48, stability=0.001, output=0.005, force=1e-6, guard=1),
    section=("wall", 0.5),
    probes={
        "land": Probe("wall", "N11", u=0.5, theta=0.0, region="land"),
        "panel": Probe("wall", "N11", u=0.5, theta=0.4, region="acreage"),
    },
)


def run(case, loads):
    start = perf_counter()
    result = compression(drawing(case), loads, **OPTIONS)
    elapsed = perf_counter() - start
    decision = result.reference.accepted

    def report(item):
        row = asdict(item)
        row["case"] = item.case.name
        if item.interval is None:
            row["decision"] = "unresolved"
        else:
            lo, hi = item.interval
            row["decision"] = "below" if lo > 1 else "above" if hi < 1 else "overlap"
        return row

    return dict(
        seconds=elapsed,
        steps=len(result.reference.history),
        peak_rss=getrusage(RUSAGE_SELF).ru_maxrss,
        selection=None if decision is None else [decision[k] for k in ("elements", "order", "fit")],
        trials=[(s["elements"], s["order"], s["axis"]) for s in result.reference.history],
        readings=[report(item) for item in result.readings],
    )


def check(grouped, separate):
    if len(separate) != len(grouped["readings"]):
        raise ValueError("Check every compression case.")
    for item, fresh in zip(grouped["readings"], separate, strict=True):
        if fresh["trials"] != grouped["trials"] or fresh["selection"] != grouped["selection"]:
            raise ValueError("Different refinement decisions.")
        (other,) = fresh["readings"]
        if any(item[key] != other[key] for key in ("case", "decision", "reason")):
            raise ValueError("The independent decision changed.")
        if item["interval"] is None:
            raise ValueError("Unresolved load. Keep the run for diagnosis.")
        for key in ("factor", "interval", "pickup", "total", "start"):
            np.testing.assert_allclose(item[key], other[key], rtol=2e-8)
        np.testing.assert_allclose(item["support"], other["support"], atol=0.001)
        for k, v in item["values"].items():
            np.testing.assert_allclose(v, other["values"][k], rtol=2e-8)


def compare(case, together_first):
    if together_first:
        grouped = run(case, CASES)
    separate = [run(case, (case_load,)) for case_load in CASES]
    if not together_first:
        grouped = run(case, CASES)
    data = dict(**asdict(case), together_first=together_first, grouped=grouped, separate=separate)
    emit(**data)
    check(grouped, separate)


if __name__ == "__main__":
    for i, (width, thickness) in enumerate(
        ((4.0, 0.300), (4.0, 0.325), (2.0, 0.325), (6.0, 0.325))
    ):
        compare(Case(width=width, thickness=thickness), i % 2 == 1)
