"""Linear split-section comparison with NASA/TM-2010-216876, Tables 2.1 and 6.2.

Inches and lbf. The default is a single 24-element level. Pass --study for
separate meridian and harmonic refinement. Pass --ends for the effect of
solid end lands while retaining smeared ribs in the acreage.
"""

from __future__ import annotations

import argparse
from time import perf_counter

from orthogrid_cylinders import INCREMENT, land, model

import tensyl as ts

# Published linear STAGS predictions, Design 1, smeared with axial weld lands.
REFERENCE = {"inward": 2693, "outward": 4077}


def analysis(side, *, elements=24, order=48, ends=False):
    """Use every trial order, including those that break the sixfold symmetry."""
    base = model(1, side, elements=elements, ends=ends)
    seam = ts.Land(section=land(0.1, side), count=6, width=4.0)
    coupled = base.fourier(orders=range(0, order + 1, 6), lands={"wall": seam})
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", action="store_true")
    parser.add_argument("--ends", action="store_true")
    args = parser.parse_args()
    run(args.study, args.ends)
