"""Compare one automatic search with four fresh ones on the same drawing."""

import sys
from dataclasses import asdict
from statistics import median, quantiles

from .batch import CASES, Case, check, emit, run
from .review import rows
from .score import paired
from .timing import interleave

# Five rotations through the four drawings. Reverse the order of the
# drawings on alternate rotations to vary which path
# runs first at each geometry. Both cold processes use the nominal land.
DRAWINGS = ((4.0, 0.325), (4.0, 0.300), (2.0, 0.325), (6.0, 0.325))
METHODS = ("shared", "separate")


def drawing(repeat):
    index = max(repeat - 1, 0)
    cycle, slot = divmod(index, len(DRAWINGS))
    width, gauge = DRAWINGS[slot if cycle % 2 == 0 else 3 - slot]
    return Case(width=width, thickness=gauge)


def timed(_, method, repeat):
    case = drawing(repeat)
    groups = [CASES] if method == "shared" else [(load,) for load in CASES]
    results = [run(case, group) for group in groups]
    emit(
        **asdict(case),
        method=method,
        repeat=repeat,
        results=results,
        process_peak_bytes=max(r["peak_rss"] for r in results)
        * (1 if sys.platform == "darwin" else 1024),
    )


def score(records):
    """Require identical decisions at each load before comparing elapsed times."""
    pairs = {(r["repeat"], r["method"]): r for r in records}
    if len(pairs) != len(records) or set(pairs) != {
        (i, method) for i in range(-1, 21) for method in METHODS
    }:
        raise ValueError("Require one cold, one discarded and twenty warm pairs.")
    data = {method: [] for method in METHODS}
    for i in range(-1, 21):
        shared, separate = [pairs[i, method] for method in METHODS]
        (common,) = shared["results"]
        if [r["case"] for r in common["readings"]] != [c.name for c in CASES]:
            raise ValueError("Missing or reordered loads.")
        check(common, separate["results"])
        for method in METHODS:
            row = pairs[i, method]
            if any(row[k] != v for k, v in asdict(drawing(i)).items()):
                raise ValueError("The sweep drawing changed.")
            trials = row["results"]
            if any(not 0 < t["seconds"] < float("inf") or t["steps"] <= 0 for t in trials):
                raise ValueError("Missing timing or solution.")
            data[method].append(sum(t["seconds"] for t in trials))

    def stats(method):
        cold, _, *warm = data[method]
        return dict(
            cold_s=cold,
            cold_peak_bytes=pairs[-1, method]["process_peak_bytes"],
            median_s=median(warm),
            p95_s=quantiles(warm, n=20, method="inclusive")[-1],
            warm=warm,
            unresolved=0,
        )

    shared, separate = map(stats, METHODS)
    ratio, low, high = paired(shared, separate)
    return dict(shared=shared, separate=separate, ratio=ratio, low=low, high=high)


if __name__ == "__main__":
    if sys.argv[1:] == ["score"]:
        emit(**score(rows("fold/batch_time")[1:]))
    elif len(sys.argv) == 1:
        interleave([("sweep", m) for m in METHODS], timed, "benchmarks.wavelet.batch_time")
    else:
        timed(sys.argv[1], sys.argv[2], -1)
