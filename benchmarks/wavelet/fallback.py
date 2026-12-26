"""Recheck rejected cubic trials using only larger polynomial fields.

Each comparison is on one meridian. A failed balance at order 36
requires a fresh 48-element calculation, with both angular tests there.
"""

from dataclasses import asdict, replace
from time import perf_counter

from tensyl.shells.analysis.linear_guard import check_window

from .assembly import ERRORS
from .integration import Fit, cases, drawing, emit
from .review import key, rows
from .study import CHECK, Barrel, solve
from .symmetry import PAIRED
from .windows import _first, _preload

LARGER = ((42, replace(PAIRED, stock=7, panel=8)), (48, Fit(stock=8, panel=9, reflect=True)))


def compare(case):
    start = perf_counter()
    history = []
    data = dict(**asdict(case), history=history, selected=None, reason="unresolved")
    try:
        base = drawing(case)
        state, trial = _preload(base, 36, PAIRED)
        history.append(trial)
        candidate = _first(state, trial)
        passed = trial["force_ok"]
        for n, fit in LARGER:
            state, row = _preload(base, n, fit)
            history.append(row)
            then = perf_counter()
            check = check_window(state, range(n + 1), candidate, equilibrium_tolerance=1e-7)
            row.update(window=asdict(check), check_s=perf_counter() - then)
            change = max(abs(trial[k] / row[k] - 1) for k in ("pickup", "shortening"))
            row.update(reading_change=change)
            passed &= check.passed and row["force_ok"] and change <= 0.005
        if passed:
            data.update(selected=36, reason="within_window")
        else:
            data.update(reason="force" if not all(r["force_ok"] for r in history) else "angular")
    except ERRORS as exc:
        data.update(diagnostic=str(exc))
    return dict(**data, total_s=perf_counter() - start)


def sweep():
    old = rows("assembly/windows")
    prior = {key(r): r for r in old}
    drawings = cases("holdout") + cases("matrix")
    if len(old) != 70 or len(prior) != 70 or len(set(drawings)) != 70 or len(drawings) != 70:
        raise ValueError("Require the 70 distinct development drawings.")
    for case in drawings:
        row = prior[key(asdict(case))]
        if row["reason"] == "within_window":
            continue
        if row["reason"] == "meridian_unresolved":
            case = replace(case, elements=2 * case.elements)
        result = compare(case)
        # Score on the same meridian only after the two tests have made their decision.
        try:
            ref = solve(Barrel(case), CHECK).metrics
            result.update(reference=ref)
            first = result["history"][0]
            if "kip" in first:
                result.update(
                    error_pct=100 * (first["kip"] / ref["kip"] - 1),
                    pickup_error=abs(first["pickup"] / ref["pickup"] - 1),
                )
        except ERRORS as exc:
            result.update(reference_error=str(exc))
        emit(**result)


if __name__ == "__main__":
    sweep()
