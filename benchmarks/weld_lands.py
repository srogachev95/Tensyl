"""Linear split-section comparison with NASA/TM-2010-216876, Tables 2.1 and 6.2.

Inches and lbf. The default is a single 24-element level. Pass --study for
separate meridian and harmonic refinement. Pass --ends for the effect of
solid end lands while retaining smeared ribs in the acreage.
"""

from __future__ import annotations

import argparse
from dataclasses import replace
from time import perf_counter

from orthogrid_cylinders import INCREMENT, land, model

import tensyl as ts

# Published linear STAGS predictions, Design 1, smeared with axial weld lands.
REFERENCE = {"inward": 2693, "outward": 4077}


def drawing(side, *, elements=24, order=48, ends=False):
    """Use every trial order, including those that break the sixfold symmetry."""
    base = model(1, side, elements=elements, ends=ends)
    seam = ts.Land(section=land(0.1, side), count=6, width=4.0)
    return base.fourier(orders=range(0, order + 1, 6), lands={"wall": seam})


def analysis(side, *, elements=24, order=48, ends=False):
    coupled = drawing(side, elements=elements, order=order, ends=ends)
    state = coupled.solve(INCREMENT, geometry="linear")
    check = state.linear_buckling(orders=range(order + 1))
    return state, check


def run(study, ends):
    levels = [(24, 48)]
    if study:
        levels = [(24, n) for n in (24, 48, 96, 120, 180, 240)] + [(48, 240), (72, 180)]
    print(
        "side elements max_order STAGS predicted dominant share residual wider_error pickup seconds"
    )
    for elements, n in levels:
        for side in REFERENCE:
            t = perf_counter()
            r, s = analysis(side, elements=elements, order=n, ends=ends)
            higher = r.equilibrium_error(orders=range(0, n + 13, 6))
            pickup = r.pickup("wall", u=0.5)["pickup"][0]
            print(
                side,
                elements,
                n,
                None if ends else REFERENCE[side],
                None if s.factor is None else round(s.factor * 1000, 3),
                s.dominant_order,
                round(max(s.energy_fractions), 3),
                s.residual,
                round(higher, 6),
                round(pickup, 4),
                round(perf_counter() - t, 2),
                flush=True,
            )


def trace(study, ends):
    """Follow the updated branch and test its first sampled loss, without tuning to STAGS."""
    levels = [(24, 24), (24, 48), (48, 48), (24, 96), (48, 96)] if study else [(48, 48)]
    print("side elements order fold first_loss dominant at_fold work_before work_after wider_error")
    for elements, n in levels:
        for side in REFERENCE:
            shell = drawing(side, elements=elements, order=n, ends=ends)
            inc = replace(INCREMENT, axial_force=-3.0e6 if side == "inward" else -4.5e6)
            path = shell.trace(inc, step=0.08, steps=45, tolerance=1.0e-8, stop_after_turns=1)
            if not path.turns:
                raise ArithmeticError(f"Unresolved turn: {path.status}, {path.rejected}")
            check = path.buckling(orders=range(n + 1))
            if check.factor is None:
                raise ArithmeticError(check.status)
            higher = check.before.solution().equilibrium_error(orders=range(0, n + 13, 6))
            scale = -inc.axial_force / 1000
            print(
                side,
                elements,
                n,
                round(path.turns[0].factor * scale, 3),
                round(check.factor * scale, 3),
                check.order,
                check.turn is not None,
                *check.work[0],
                round(higher, 6),
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", action="store_true")
    parser.add_argument("--ends", action="store_true")
    parser.add_argument("--trace", action="store_true")
    args = parser.parse_args()
    (trace if args.trace else run)(args.study, args.ends)
