"""Move the land alone through three explicitly drawn positions.

NASA/TM-2010-216876, Tables 2.1 and 6.2 report the smeared-land loads.
The middle and far positions below are diagnostic changes to the geometry.
Keep the shell reference at the skin middle and the acreage ABD unchanged.
"""

from dataclasses import replace

import numpy as np

from .cylinder import Cylinder
from .length import refine
from .pencil import DIMENSIONS, Case, apply_band
from .study import CHECK, SIDES, emit, solve

PUBLISHED = {"inward": (2693, 4326, 599), "outward": (4077, 6532, 888)}
POSITIONS = {"flush": 0.0, "middle": 0.5, "far": 1.0}


def position(side, design, placement, elements=24):
    """Place the back face at the near skin face, the middle, or the far face."""
    t = DIMENSIONS[design - 1][0]
    baseline = Case(side, design, elements=elements)
    extra = t * POSITIONS[placement]
    return replace(baseline, eccentricity=-extra / (baseline.thickness - t))


def offset(case):
    t = DIMENSIONS[case.design - 1][0]
    sign = 1 if case.side == "outward" else -1
    return sign * (case.thickness - t) * (0.5 - case.eccentricity)


def stress(state):
    zero = state.families[0]
    return zero.barrel.stress(state.q, zero.phi, zero.theta)


def work(original, trial):
    """Hold the original mode. Change elastic work first, then initial stress."""
    k = original.metrics["phase"]
    v = original.vectors[k][0]
    f, g = original.families[k], trial.families[k]
    if not (np.array_equal(f.phi, g.phi) and np.array_equal(f.fixed, g.fixed)):
        raise ArithmeticError("Compare the same motion in the same coordinates.")
    elastic = v @ apply_band(g.K, v)
    previous = -(v @ apply_band(f.geometric(stress(original)), v))
    current = -(v @ apply_band(g.geometric(stress(trial)), v))
    fixed = 1000 * elastic / current
    if not (min(previous, current) > 0 and trial.metrics["kip"] <= fixed * (1 + 1e-7)):
        raise ArithmeticError("The minimum must not exceed the trial quotient.")
    return dict(
        elastic_ratio=elastic,
        compression_ratio=current / previous,
        elastic_only_kip=1000 * elastic / previous,
        both_kip=fixed,
    )


def compare(side, design):
    original = solve(Cylinder(position(side, design, "flush", 48)), CHECK)
    for label in POSITIONS:
        case = position(side, design, label)
        record = dict(side=side, design=design, location=label, offset_in=offset(case))
        try:
            trial = (
                original if label == "flush" else solve(Cylinder(replace(case, elements=48)), CHECK)
            )
            paired = refine(case, auto_order=True)
            if paired["factor"] is None:
                raise ArithmeticError(paired["reason"])
            best = max(paired["history"], key=lambda r: (r["level"], r["order"]))
            kip = 1000 * paired["factor"]
            published = PUBLISHED[side][design - 1]
            record.update(
                status=paired["reason"],
                published_kip=published,
                kip=kip,
                difference_pct=100 * (kip / published - 1),
                elements=best["elements"],
                cutoff=best["order"],
                trials=len(paired["history"]),
                section=best["section"],
                phases=[-1000 / f["value"] for f in best["families"]],
                split48=trial.metrics,
                fixed_mode48=work(original, trial),
            )
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            record.update(status="unresolved", diagnostic=str(exc))
        yield record


if __name__ == "__main__":
    for side in SIDES:
        for design in range(1, 4):
            for record in compare(side, design):
                emit(**record)
