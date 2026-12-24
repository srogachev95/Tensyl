"""Cold and repeated sizing passes at the default tolerances. Use one process per run."""

import argparse
import json
import platform
import resource
import subprocess
from time import perf_counter

import numpy as np

import tensyl as ts


def run(*, verify=False):
    alloy = ts.IsotropicMaterial(70e9, 0.3, density=2700)
    panel = ts.Skin(thickness=0.02, material=alloy)
    land = ts.prepare(ts.Skin(thickness=0.022, material=alloy))
    shell = ts.Shell(
        surface=ts.Cylinder(1, 2),
        section=ts.prepare(panel),
        elements=6,
        regions=(ts.Pattern(count=3, width=0.1).region("seam", land),),
    )
    model = ts.Assembly({"b": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    sweep = model.designs({"b": ts.SkinSweep(panel, thickness=np.linspace(0.019, 0.021, 8))})
    case = ts.Case(name="pull", axial_force=1e4)
    probes = {"rim": ts.Probe("b", "axial", u=1.0)}
    times = []
    for _ in range(3):
        start = perf_counter()
        result = sweep.progressive(case, probes=probes, constraints={"rim": (0.0, 1.0)})
        times.append(perf_counter() - start)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    receipt = dict(
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        host=platform.machine(),
        first=times[0],
        warm_median=float(np.median(times[1:])),
        peak_bytes=rss if platform.system() == "Darwin" else 1024 * rss,
        variant="sweep",
        rows=result.history.height,
        solves=result.history["angular_levels"].sum(),
        candidates=len(sweep),
        decisions=result.summary["decision"].to_list(),
        winner=result.winner,
        columns=result.history["columns"].unique().sort().to_list(),
        max_motion=result.history["motion"].max(),
        max_work=result.history["work"].max(),
    )
    if verify:
        # Independent of the stopping policy and excluded from timing and RSS.
        fine = sweep.solve(case, probes=probes, accuracy=ts.Accuracy(min_pairs=12, max_pairs=12))
        last = result.history.group_by("candidate").last().sort("candidate")
        rim = fine["rim"].to_numpy()
        if not np.all((rim > 0) & (rim < 1)) or result.winner != fine["mass"].arg_min():
            raise ArithmeticError(
                "The wider solve disagrees on feasibility or the lightest design."
            )
        receipt.update(
            check_orders=fine["equilibrium_orders"][0].to_list(),
            largest_relative_change=float(np.max(np.abs(last["rim"].to_numpy() / rim - 1))),
        )
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify", action="store_true", help="Replay every design at twelve pairs."
    )
    print(json.dumps(run(verify=parser.parse_args().verify), allow_nan=False))
