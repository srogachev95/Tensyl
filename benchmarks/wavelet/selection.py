"""Choose the smallest tested field for load and pickup at fixed meridian mesh.

Spend two fully rebalanced searches on the union of the trial spaces.
They can reject an answer even if every cheaper prediction agrees.
This deliberately expensive selection supplies a comparison for later
residual screens. It cannot settle the meridian or the mode cluster.
"""

from dataclasses import asdict, replace
from time import perf_counter

import numpy as np

from tensyl.shells.analysis.linear_check import guard

from .integration import COARSE, INCREMENT, WIDE, Case, drawing, emit
from .review import key, rows

STOCK = (("wall/land:0:stock", 0, 0),)
PANELS = tuple((f"wall/land:0:{side}", 0, 0) for side in ("left", "right"))


def spaces(sharp):
    parent = replace(COARSE, sharp=sharp)
    # Each step through six more orders adds one sine and cosine to the
    # equilibrium and four real harmonic columns to a paired family.
    return (
        ("parent", 24, parent),
        ("next", 30, parent),
        ("wider", 36, parent),
        ("stock", 24, replace(parent, details=STOCK)),
        ("degree", 24, replace(parent, stock=8, panel=9)),
        ("panels", 24, replace(parent, details=PANELS)),
        ("uniform", 24, replace(parent, details=STOCK + PANELS)),
    )


def sample(base, order, fit, u):
    model = base.fourier(range(0, order + 1, 6), enrichment=fit)
    state = model.solve(INCREMENT, geometry="linear")
    mode = state.linear_buckling(orders=range(order + 1))
    section = state.pickup("wall", u=u)
    return mode, dict(
        columns=model.width,
        factor=mode.factor,
        interval=mode.factor_interval,
        status=str(mode.status),
        families=[asdict(f) for f in mode.families],
        pickup=section["pickup"][0],
        balance=mode.equilibrium_residual,
        residual=mode.residual,
    )


def compare(candidate, guards):
    tests = []
    for mode, ref in guards:
        test = guard(candidate["factor"], mode, 6, 0.001)
        relative = abs(candidate["pickup"] / ref["pickup"] - 1)
        tests.append(dict(**test, pickup_error=relative))
    return tests


def passed(tests):
    return all(t["passed"] and t["pickup_error"] <= 0.005 for t in tests)


def select(case, start=0.0, end=1.0, *, budget=9):
    then = perf_counter()
    base = drawing(case)
    sharp = (start, end) == (0, 1)
    if not sharp:
        strip = next(iter(base.assembly.region_map.values()))
        base = base.with_regions({"wall": (replace(strip, start=start, end=end),)})
    history = []
    result = dict(**asdict(case), start=start, end=end, history=history, selected=None)

    def finish(reason):
        return dict(**result, reason=reason, total_s=perf_counter() - then)

    union = replace(COARSE, sharp=sharp, stock=8, panel=9, details=STOCK + PANELS)
    queue = [("guard", 42, union), ("guard", 48, union), *spaces(sharp)]
    guards = []
    for name, n, fit in queue:
        if len(history) >= budget:
            return finish("solve_limit")
        row = dict(name=name, order=n, fit=asdict(fit))
        history.append(row)
        trial = perf_counter()
        try:
            mode, data = sample(base, n, fit, (start + end) / 2)
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row.update(seconds=perf_counter() - trial, diagnostic=str(exc))
            return finish("failed_solve")
        row.update(**data, seconds=perf_counter() - trial)
        if mode.factor_interval is None or data["pickup"] in (None, 0):
            return finish("missing_bound_or_pickup")
        if name == "guard":
            if guards and not passed(compare(guards[0][1], [(mode, data)])):
                return finish("guards_disagree")
            guards.append((mode, data))
            continue
        row["tests"] = compare(data, guards)
        if passed(row["tests"]):
            result["selected"] = name
            return finish("compared_on_mesh")
    return finish("no_candidate")


if __name__ == "__main__":
    # Retest every development drawing where order 24 lost the load
    # tolerance. The selection itself cannot read any reference values.
    for row in rows("peer/sweep"):
        if row["name"] == "F24L6P7R0.25" and abs(row["error_pct"]) > 0.1:
            emit(**select(Case(*key(row))))
    for sample_case, a, b in (
        (Case(), 0, 1),
        (WIDE, 0, 1),
        (Case(), 0, 0.61),
        (Case(), 0.425, 0.575),
        (WIDE, 0.25, 0.75),
    ):
        emit(**select(sample_case, a, b))
