"""Cold and repeated sizing passes at the default tolerances. Use one process per run."""

import json
import platform
import resource
import subprocess
from time import perf_counter

import numpy as np

import tensyl as ts


def run():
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
    times = []
    for _ in range(3):
        start = perf_counter()
        result = sweep.progressive(
            case, probes={"rim": ts.Probe("b", "axial", u=1.0)}, constraints={"rim": (0.0, 1.0)}
        )
        times.append(perf_counter() - start)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        host=platform.machine(),
        first=times[0],
        warm_median=float(np.median(times[1:])),
        peak_bytes=rss if platform.system() == "Darwin" else 1024 * rss,
        variant="sweep",
        rows=result.history.height,
        candidates=len(sweep),
        decisions=result.summary["decision"].to_list(),
        winner=result.winner,
        columns=result.history["columns"].unique().sort().to_list(),
        max_motion=result.history["motion"].max(),
        max_work=result.history["work"].max(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
