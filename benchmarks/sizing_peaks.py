"""Check compression peaks on the seven NASA land drawings from sizing_pilot.

Use one 24-element meridian, zero pressure and 1,000 kip axial compression.
Report the most negative nominal stringer stress in psi over both fibers.
Use the same 256 angles per repeat on all fields, and a denser sample as a
separate check at 48. The 96-order solution is independent of the stop rule.
"""

import json
import subprocess

from sizing_pilot import PILOT
from weld_lands import INCREMENT, drawing

import tensyl as ts


def compare(spec):
    design, side, width, thickness, eccentricity = spec
    base = drawing(
        side,
        design=design,
        width=width,
        thickness=thickness,
        eccentricity=eccentricity,
    ).base
    peak = ts.Peak(
        "wall",
        "axial_stress",
        criterion="min",
        member="stringer",
        angles=256,
        region="acreage",
    )
    service = base.solve(
        INCREMENT,
        geometry="linear",
        probes={"rib": peak},
        accuracy=ts.Accuracy(enrichment="fixed", max_order=48, min_pairs=8, max_pairs=8),
    )
    proof = service.convergence
    coarse, fine = proof.history[-2:]
    if coarse["orders"] != list(range(0, 25, 6)) or fine["orders"] != list(range(0, 49, 6)):
        raise ArithmeticError("Expected the matched 24 and 48 order solutions.")
    reading = proof.quantity("rib")
    wider = base.fourier(orders=range(0, 97, 6), enrichment="fixed").solve(
        INCREMENT, geometry="linear"
    )
    reference, site = peak.find(wider)
    return dict(
        drawing=spec,
        coarse=reading["previous"],
        value=reading["estimate"],
        reference=reference,
        previous_location=reading["previous_location"],
        location=reading["location"],
        reference_location=repr(site),
        quality=reading["quality"],
        reason=reading["reason"],
        numerical=reading["numerical"],
        sampling_change=reading["sampling_change"],
        cross_change=reading["cross_change"],
        edge_transition=reading["edge_transition"],
    )


if __name__ == "__main__":
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    for spec in PILOT:
        print(json.dumps(dict(revision=revision, **compare(spec)), allow_nan=False), flush=True)
