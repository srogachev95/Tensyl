"""Time the fixed six-land searches, including preparation and section readings.

A fresh interpreter supplies each cold row. Imports occur before the
timer starts. Warm rows rotate the order of the methods and rib sides.
The resident high-water mark belongs to the process, so only the cold
rows separate the memory costs of the methods.
"""

import os
import platform
import subprocess
import sys
from dataclasses import asdict
from importlib.metadata import version
from itertools import product
from resource import RUSAGE_SELF, getrusage
from time import perf_counter

from .integration import Case, Fit, emit, run
from .study import SIDES, Barrel, Space, solve

METHODS = {"common": None, "reflect": None, "split6": (6, 14), "split8": (8, 20)}
CIRCLE = {"single": 18, "altered": 18}
SPLIT = {"split4": (4, 10), "split5": (5, 12), "split6": (6, 14), "split8": (8, 20)}
THREADS = ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS", "OMP_NUM_THREADS")


def timed(side, name, repeat):
    if side in CIRCLE:
        from .circle import measure as full_circle

        settings = CIRCLE[side] if name == "common" else SPLIT[name]
        record = full_circle(side, settings)
        peak = getrusage(RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
        emit(**record, name=name, repeat=repeat, process_peak_bytes=peak)
        return
    case = Case(side)
    record = dict(side=side, name=name, repeat=repeat)
    then = perf_counter()
    try:
        if name in ("common", "reflect"):
            _, mode, metrics = run(case, Fit(reflect=name == "reflect"))
            record.update(metrics, families=[asdict(f) for f in mode.families])
        else:
            bar = Barrel(case)
            space = Space("split", degrees=METHODS[name])
            record.update(prepare_s=perf_counter() - then)
            solution = solve(bar, space)
            record.update(solution.metrics, status="predicted")
    except (ArithmeticError, RuntimeError, ValueError) as exc:
        record.update(status="unresolved", diagnostic=str(exc))
    elapsed = perf_counter() - then
    peak = getrusage(RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    emit(**record, total_s=elapsed, process_peak_bytes=peak)


def measure(*, circle=False):
    pairs = list(product(CIRCLE, ("common", *SPLIT))) if circle else list(product(SIDES, METHODS))
    interleave(pairs, timed, "benchmarks.wavelet.timing")


def interleave(pairs, evaluate, driver):
    """Start each cold process separately and rotate all warm trials together."""
    if any(os.getenv(k) != "1" for k in THREADS):
        raise ValueError(f"Set each thread count to one in the environment: {THREADS}")
    emit(
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        python=platform.python_version(),
        platform=platform.platform(),
        precision="float64",
        packages={k: version(k) for k in ("numpy", "scipy", "numba", "polars")},
        threads={k: os.getenv(k) for k in THREADS},
        cache="Existing Numba disk cache retained",
    )
    for side, name in pairs:
        subprocess.run([sys.executable, "-m", driver, side, name], check=True)
    for i in range(21):
        # Discard the first pass in the shared interpreter from warm statistics.
        for side, name in pairs:
            evaluate(side, name, i)
        pairs.append(pairs.pop(0))


if __name__ == "__main__":
    if len(sys.argv) == 1:
        measure()
    elif sys.argv[1:] == ["circle"]:
        measure(circle=True)
    else:
        timed(sys.argv[1], sys.argv[2], -1)
