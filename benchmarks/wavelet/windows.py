"""Check a cubic first load twice before accepting it on the 24-element mesh.

The split reference is only read for scoring. A rejected candidate gets
a direct search on the last rebalanced field for comparison. That search
has no independent wider check of its own.
"""

import sys
from dataclasses import asdict
from resource import RUSAGE_SELF, getrusage
from time import perf_counter

from tensyl.shells.analysis.linear_guard import check_window

from .assembly import ERRORS, FIT
from .integration import INCREMENT, Case, Fit, cases, drawing, emit
from .review import key, rows
from .study import SIDES
from .symmetry import PAIRED
from .timing import interleave

FIELDS = ((18, FIT), (24, Fit(stock=4, panel=4, reflect=True)), (36, PAIRED))


def _preload(base, order, fit):
    then = perf_counter()
    model = base.fourier(range(0, order + 1, 6), enrichment=fit)
    prepared = perf_counter()
    state = model.solve(INCREMENT, geometry="linear")
    loaded = perf_counter()
    row = state.pickup("wall", u=0.5).row(0, named=True)
    section = (row["land_force"] + row["acreage_force"]) / 1000
    support = state.reactions[0, 0, 0] / 1000
    applied = INCREMENT.axial_force / 1000
    start = support - applied
    return state, dict(
        order=order,
        fit=asdict(fit),
        columns=model.width,
        prepare_s=prepared - then,
        preload_s=loaded - prepared,
        recover_s=perf_counter() - loaded,
        section_kip=section,
        support_kip=support,
        start_kip=start,
        force_ok=max(abs(section - applied), abs(start + applied), abs(support)) <= 0.001,
        shortening=-state.displacements[-1, 0],
        pickup=row["pickup"],
    )


def _first(state, row):
    start = perf_counter()
    mode = state.linear_buckling(orders=range(row["order"] + 1))
    row.update(
        search_s=perf_counter() - start,
        interval=mode.factor_interval,
        residual=mode.residual,
        balance=mode.equilibrium_residual,
        families=[asdict(f) for f in mode.families],
    )
    if not (
        mode.factor_interval
        and 0 <= mode.residual <= 1e-7
        and 0 <= mode.equilibrium_residual <= 1e-7
        and sorted(f.phase for f in mode.families) == list(range(4))
    ):
        raise ArithmeticError("Incomplete direct search.")
    row["kip"] = 1000 * mode.factor
    return mode


def search(case):
    then = perf_counter()
    history = []
    data = dict(**asdict(case), history=history, reason="unresolved", selected=None)
    try:
        base = drawing(case)
        state, trial = _preload(base, *FIELDS[0])
        history.append(trial)
        candidate = _first(state, trial)
        keep = trial["force_ok"]
        for order, fit in FIELDS[1:]:
            state, row = _preload(base, order, fit)
            history.append(row)
            start = perf_counter()
            window = check_window(state, range(order + 1), candidate, equilibrium_tolerance=1e-7)
            row.update(window=asdict(window), check_s=perf_counter() - start)
            change = max(abs(trial[k] / row[k] - 1) for k in ("pickup", "shortening"))
            row.update(reading_change=change)
            keep &= window.passed and row["force_ok"] and change <= 0.005
        if keep:
            data.update(reason="within_window", selected=trial["order"])
        else:
            _first(state, row)
            if row["force_ok"]:
                data.update(reason="wider_search", selected=row["order"])
            else:
                data.update(reason="meridian_unresolved")
    except ERRORS as exc:
        data.update(diagnostic=str(exc))
    return dict(**data, total_s=perf_counter() - then)


def sweep():
    drawings = cases("holdout") + cases("matrix")
    refs = rows("common/common")
    archive = {key(r): r for r in refs}
    if len(refs) != len(archive) or len(drawings) != 70 or len(set(drawings)) != len(archive):
        raise ValueError("Require 70 distinct development drawings and references.")
    for case in drawings:
        result = search(case)
        ref = archive[key(result)]
        for row in result["history"]:
            if "kip" in row:
                row.update(
                    error_pct=100 * (row["kip"] / ref["split_kip"] - 1),
                    pickup_error=abs(row["pickup"] / ref["split_pickup"] - 1),
                )
        emit(**result)


def timed(side, name, repeat):
    result = search(Case(side))
    peak = getrusage(RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    emit(**result, repeat=repeat, name=name, process_peak_bytes=peak)


if __name__ == "__main__":
    if sys.argv[1:] == ["sweep"]:
        sweep()
    elif sys.argv[1:] == ["timing"]:
        interleave([(side, "window") for side in SIDES], timed, "benchmarks.wavelet.windows")
    else:
        timed(sys.argv[1], sys.argv[2], -1)
