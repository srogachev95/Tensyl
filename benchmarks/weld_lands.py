"""Linear split-section comparison with NASA/TM-2010-216876, Tables 2.1 and 6.2.

Inches and lbf. The default is a single 24-element level. Pass --study for
separate meridian and harmonic refinement. Pass --ends for the effect of
solid end lands while retaining smeared ribs in the acreage.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import replace
from time import perf_counter

from orthogrid_cylinders import DIMENSIONS, INCREMENT, STAGS, land, model

import tensyl as ts

# Published linear STAGS predictions, smeared with axial weld lands.
REFERENCE = {"inward": (2693, 4326, 599), "outward": (4077, 6532, 888)}


def drawing(
    side,
    *,
    elements=24,
    order=48,
    ends=False,
    design=1,
    width=4.0,
    thickness=0.325,
    eccentricity=0.0,
):
    """Use every trial order, including those that break the sixfold symmetry."""
    base = model(design, side, elements=elements, ends=ends)
    stock = land(DIMENSIONS[design - 1][0], side, thickness=thickness, eccentricity=eccentricity)
    seam = ts.Land(section=stock, count=6, width=width)
    return base.with_regions({"wall": (seam,)}).fourier(orders=range(0, order + 1, 6))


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
                None if ends else REFERENCE[side][0],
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


def specimens(trends=False):
    """Tables 2.1, 6.2, then selected slices of Figures 4.1–4.6, without duplicates."""
    for design in (1, 2, 3):
        for side in ("inward", "outward"):
            yield design, side, 0.0, 0.0, 0.0, STAGS[side][design - 1]
            yield design, side, 4.0, 0.325, 0.0, REFERENCE[side][design - 1]
        if trends:
            for width in (1.0, 6.0):
                for thickness in (0.15, 0.20, 0.325, 0.40):
                    yield design, "inward", width, thickness, 0.0, None
            for position in (0.5, 1.0):
                yield design, "inward", 4.0, 0.325, position, None


def comparisons(elements, order, trends):
    """Stream every requested prediction. Missing mode or failed solve retains its input."""
    if elements < 1 or order < 6 or order % 6:
        raise ValueError("Supply positive elements and a positive multiple of six.")
    for design, side, width, t, ecc, ref in specimens(trends):
        record = dict(
            design=design,
            side=side,
            width=width,
            thickness=t,
            eccentricity=ecc,
            reference=ref,
            elements=elements,
            order=order if width else 60,
            source="NASA/TM-2010-216876",
            prediction=None,
        )
        start = perf_counter()
        try:
            if width:
                wall = drawing(
                    side,
                    elements=elements,
                    order=order,
                    design=design,
                    width=width,
                    thickness=t,
                    eccentricity=ecc,
                )
                state = wall.solve(INCREMENT, geometry="linear")
                check = state.linear_buckling(orders=range(order + 1), max_iterations=6000)
                record.update(
                    dominant=check.dominant_order,
                    residual=check.residual,
                    wider=state.equilibrium_error(orders=range(0, order + 13, 6)),
                    pickup=state.pickup("wall", u=0.5)["pickup"][0],
                )
            else:
                base = model(design, side, elements=elements)
                check = base.solve(INCREMENT, geometry="linear").linear_buckling(orders=range(61))
                record.update(dominant=check.dominant_order, residual=check.residual)
            record["status"] = check.status
            if check.factor is not None:
                record["prediction"] = float(-INCREMENT.axial_force * check.factor / 1000)
                if ref:
                    record["difference"] = record["prediction"] / ref - 1
        except (ArithmeticError, ValueError, RuntimeError) as error:
            record.update(status="unresolved", diagnostic=str(error))
        yield dict(record, seconds=perf_counter() - start)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", action="store_true")
    parser.add_argument("--ends", action="store_true")
    parser.add_argument("--trace", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--tables", action="store_true")
    group.add_argument("--trends", action="store_true")
    parser.add_argument("--elements", type=int, default=24)
    parser.add_argument("--order", type=int, default=96)
    args = parser.parse_args()
    if args.tables or args.trends:
        if args.trace or args.ends or args.study:
            parser.error("Use --tables or --trends on the published drawing alone.")
        failed = False
        for row in comparisons(args.elements, args.order, args.trends):
            print(json.dumps(row, allow_nan=False, default=float), flush=True)
            failed |= row["prediction"] is None
        raise SystemExit(int(failed))
    (trace if args.trace else run)(args.study, args.ends)
