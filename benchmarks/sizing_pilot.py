"""Replay selected NASA/TM-2010-216876 drawings on matched production bases.

Run uv run --locked --extra solver python benchmarks/sizing_pilot.py.
The reference load is 1,000 kip in compression, with zero pressure.
Report signed section readings at the middle of the bay and the barrel.
Design 3's narrow land is reserved as the independent final comparison.
"""

import json
import math
import subprocess

from weld_lands import INCREMENT, drawing

from tensyl.shells.analysis.accuracy import evidence

# Design, rib side, width, thickness, eccentricity. Lengths in inches.
PILOT = (
    (1, "inward", 4, 0.300, 0),
    (1, "inward", 4, 0.325, 0),
    (3, "inward", 4, 0.325, 1),
    (2, "inward", 1, 0.150, 0),
    (2, "inward", 4, 0.325, 0),
    (1, "outward", 4, 0.325, 0),
    (3, "inward", 1, 0.400, 0),
)


def replay(spec):
    design, side, width, thickness, eccentricity = spec
    previous = None
    for cutoff in (24, 48, 96):
        panel = drawing(
            side,
            design=design,
            order=cutoff,
            width=width,
            thickness=thickness,
            eccentricity=eccentricity,
        )
        model = panel.base.fourier(orders=panel.orders, enrichment="fixed")
        state = model.solve(INCREMENT, geometry="linear")
        check = evidence(state, tuple(range(0, cutoff * 3 // 2 + 1, 6)), previous)
        sample = state.at("wall", u=0.5, theta=math.pi / 6, region="acreage")
        row = dict(
            drawing=spec,
            cutoff=cutoff,
            force=check["force"],
            work=check["work"],
            balance=check["balance"],
            predicted=check["predicted"],
            observed=check["observed"],
            membrane=sample.membrane_force.tolist(),
            moment=sample.moment.tolist(),
            skin=sample.skin_stress(face="inward").tolist(),
            rib=float(sample.recover().axial_stress(member="stringer", fiber="inward")),
        )
        try:
            mode = state.linear_buckling(orders=range(cutoff + 1), max_iterations=6000)
            row.update(
                estimate=1000 / mode.reciprocal,
                order=mode.dominant_order,
                status=mode.status,
                residual=mode.residual,
            )
        except (ArithmeticError, RuntimeError, ValueError) as exc:
            row.update(status="unresolved", diagnostic=str(exc))
        yield row
        previous = state


if __name__ == "__main__":
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    for spec in PILOT:
        for result in replay(spec):
            print(json.dumps(dict(revision=revision, **result), allow_nan=False), flush=True)
