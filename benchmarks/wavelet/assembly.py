"""Compare fixed sharp-strip assembly with a ladder of split polynomials.

Use the same reference gaps and displacement tests as the original comparison.
Include panels below degree ten. A short Lanczos estimate for the first shift
is now available to both full-circle searches.
"""

import sys
from dataclasses import asdict
from resource import RUSAGE_SELF, getrusage
from time import perf_counter

import numpy as np

from . import circle, groups
from .cluster import overlap
from .gap import MULTIPLICITY, count
from .integration import Case, Fit, run
from .peer import SAMPLES, cases, radial
from .review import key, rows
from .study import CHECK, SIDES, Barrel, Space, emit, quadrature, solve
from .symmetry import PAIRED
from .timing import interleave

FIT = Fit(stock=3, panel=3, reach=0, reflect=True)
ORDERS = {"inward": 18, "outward": 18, "single": 17, "altered": 18}
GAPS = {"single": 3004, "altered": 2992}
DEGREES = [(4, i) for i in range(6, 11)] + [(5, 12), (6, 14), (8, 20)]
ERRORS = (ArithmeticError, RuntimeError, ValueError, MemoryError, np.linalg.LinAlgError)


def methods(drawing):
    # Panels of degree eight already miss the full-circle load tolerance.
    start = 6 if drawing in SIDES else 8
    return {"common": ORDERS[drawing]} | {f"split{p}x{q}": (p, q) for p, q in DEGREES if q >= start}


def timed(drawing, name, repeat):
    method = methods(drawing)[name]
    start = perf_counter()
    if drawing in GAPS:
        data = circle.measure(drawing, method, fit=FIT)
    else:
        case = Case(drawing)
        try:
            if name == "common":
                _, mode, data = run(case, FIT, method)
                data.update(families=[asdict(f) for f in mode.families])
                if mode.factor_interval is None:
                    raise ArithmeticError("Missing first-load bracket.")
                data.update(lower_kip=1000 * mode.factor_interval[0])
            else:
                data = solve(Barrel(case), Space("split", degrees=method)).metrics
        except ERRORS as exc:
            data = dict(diagnostic=str(exc))
        data.update(drawing=drawing, method=method, total_s=perf_counter() - start)
    if name == "common":
        data["fit"] = asdict(FIT)
    peak = getrusage(RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    emit(**data, repeat=repeat, name=name, process_peak_bytes=peak)


def nominal(side):
    case = Case(side)
    bar = Barrel(case)
    ref = solve(bar, CHECK, count=3)
    theta, w = quadrature(SAMPLES, bar.edge, extra=12)
    gap = groups.gap_above_first(ref.loads)
    expected = count(ref, gap)
    for name, method in methods(side).items():
        try:
            if name == "common":
                row = groups.audit(case, FIT, method)
            else:
                s = solve(bar, Space("split", degrees=method), count=3)
                counts = count(s, gap)
                if counts != expected:
                    raise ArithmeticError(f"Expected {expected} below {gap} kip, got {counts}.")
                matches = []
                for k, n in enumerate(counts):
                    if n >= 3 or n != np.sum(1000 * s.loads[k] < gap):
                        raise ArithmeticError("Missing spectral witness above the group.")
                    if n:
                        a, b = (radial(x, k, theta, w)[:, :n] for x in (ref, s))
                        if min(np.linalg.matrix_rank(a), np.linalg.matrix_rank(b)) != n:
                            raise ArithmeticError("Incomplete radial group.")
                        matches.append(overlap(a, b)[1])
                row = dict(
                    gap_kip=gap,
                    split_counts=counts,
                    multiplicity=sum(np.multiply(MULTIPLICITY, counts)),
                    spectrum=(1000 * s.loads).tolist(),
                    min_squared_cosine=min(matches),
                )
        except ERRORS as exc:
            row = dict(diagnostic=str(exc))
        emit(drawing=side, name=name, method=method, reference=ref.metrics, **row)


def comparisons():
    for side in SIDES:
        nominal(side)
    for drawing, gap in GAPS.items():
        order = ORDERS[drawing]
        for name, degrees in methods(drawing).items():
            if name == "common":
                continue
            try:
                data = circle.compare(drawing, gap, degrees, order, fit=FIT)
            except ERRORS as exc:
                data = dict(diagnostic=str(exc))
            emit(drawing=drawing, name=name, degrees=degrees, order=order, gap_kip=gap, **data)


def sweep():
    """Challenge the cheap trial on the development set before any routing change."""
    expected = cases("holdout") + cases("matrix")
    archive = rows("common/common")
    refs = {key(r): r for r in archive}
    if len(expected) != len(set(expected)) or len(refs) != 70 or len(archive) != len(expected):
        raise ValueError("Use all 70 distinct development drawings.")
    for case in expected:
        ref = refs[key(asdict(case))]
        for order, fit in ((18, FIT), (36, PAIRED)):
            try:
                _, mode, data = run(case, fit, order)
                if mode.factor_interval is None:
                    raise ArithmeticError("Missing first-load bracket.")
                data.update(
                    error_pct=100 * (data["kip"] / ref["split_kip"] - 1),
                    pickup_error=abs(data["pickup"] / ref["split_pickup"] - 1),
                    previous_kip=ref["kip"],
                )
            except ERRORS as exc:
                data = dict(diagnostic=str(exc))
            emit(**asdict(case), order=order, **data)


if __name__ == "__main__":
    if sys.argv[1:] == ["groups"]:
        comparisons()
    elif sys.argv[1:] == ["sweep"]:
        sweep()
    elif sys.argv[1:] == ["timing"]:
        pairs = [(drawing, name) for drawing in ORDERS for name in methods(drawing)]
        interleave(pairs, timed, "benchmarks.wavelet.assembly")
    else:
        timed(sys.argv[1], sys.argv[2], -1)
