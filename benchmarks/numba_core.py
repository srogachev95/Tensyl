"""Time one first call and five repeats in a fresh process per case.

Run with uv run --extra solver python benchmarks/numba_core.py [case ...].
Preparation precedes the first call. The sweep rate counts design/case pairs
per second. Other rates count searches or optimizations per second. Peak
resident memory includes imports, compilation and all six calls, in decimal MB.
"""

import argparse
import json
import math
import os
import platform
import resource
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from statistics import median
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
# Elements per head, designs, rows per chunk, circumferential orders.
SWEEPS = {
    "sweep32": (8, 512, 128, None),
    "sweep160": (40, 256, 64, None),
    "orders160": (40, 128, 32, range(81)),
    "memory160": (40, 128, 256, range(81)),
}
STAGES = {"stage_uniform": "uniform", "stage_lands": "seams", "stage_pads": "single"}
CASES = (*SWEEPS, "lands48", "gauges12", *STAGES, "sizing")


def sweep(case):
    from assembly import cases, population, probes

    n, count, size, orders = SWEEPS[case]
    designs = population(n, count)

    def solve(first):
        stop = size // len(cases) if first else count
        table = designs.solve(cases, probes=probes, size=size, orders=orders, stop=stop)
        if len(table) != stop * len(cases) or not table["converged"].all():
            raise ArithmeticError("A sweep row is missing or did not converge.")
        if orders and table["orders_positive"].null_count():
            raise ArithmeticError("Indeterminate order scan.")
        return len(table)

    return solve


def lands():
    from weld_lands import INCREMENT, drawing

    wall = drawing("inward")
    state = wall.base.fourier(orders=wall.orders, enrichment="fixed").solve(
        INCREMENT, geometry="linear"
    )

    def buckle(first):
        result = state.linear_buckling(orders=range(49))
        if result.factor is None or not math.isclose(
            result.factor * 1000, 2693.05, rel_tol=0, abs_tol=0.02
        ):
            raise ArithmeticError(f"Check the frozen load and mode, {result!r}")
        return 1

    return buckle


def gauges():
    from weld_lands import INCREMENT, drawing

    from tensyl.shells.analysis._stage_sweep import frozen

    def prepare(t):
        wall = drawing("inward", thickness=t)
        return wall.base.fourier(orders=wall.orders, enrichment="fixed")

    thickness = [0.2, 0.225, 0.25, 0.275, 0.3, 0.31, 0.32, 0.325, 0.33, 0.35, 0.375, 0.4]

    def series(first):
        factors = frozen(thickness, prepare, INCREMENT, range(49), lambda result: result.factor)
        if not all(value and math.isfinite(value) for value in factors):
            raise ArithmeticError("Unresolved landed gauge.")
        if not math.isclose(1000 * factors[7], 2693.05, rel_tol=0, abs_tol=0.02):
            raise ArithmeticError("Check the 0.325 in gauge.")
        return len(factors)

    return series


def stage(variant):
    from patterned_stage import specimen

    import tensyl as ts
    from tensyl import study

    bound = study.prepare(specimen(variant, 6, "off"))
    test = ts.DeltaPressure(target="dome", through=-5.0e4, reaction="skirt.start")

    def path(first):
        result = bound.model.capability(
            test,
            preload=bound.cases["ascent"],
            preload_loads=bound.loads["ascent"],
            orders=range(7),
            steps=2,
        )
        if result.status != "tested_bound":
            raise ArithmeticError(f"Check the {variant} pressure path, {result.status}")
        return 1

    return path


def sizing():
    sys.path.insert(0, str(ROOT / "docs/examples/scripts"))
    from sizing import population, refine

    designs, _ = population(24)
    stock = designs.design(274)

    def optimize(first):
        model, _ = refine(stock)
        if round(model.assembly.mass, 2) != 496.87:
            raise ArithmeticError("Check the sizing example against the refined design.")
        return 1

    return optimize


def measure(case):
    if case in SWEEPS:
        run = sweep(case)
    elif case == "gauges12":
        run = gauges()
    elif case in STAGES:
        run = stage(STAGES[case])
    else:
        run = lands() if case == "lands48" else sizing()
    times = []
    for i in range(6):
        start = perf_counter()
        count = run(i == 0)
        times.append(perf_counter() - start)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    warm = median(times[1:])
    return dict(
        case=case,
        **({"liquid_level": "fixed_level"} if case in STAGES else {}),
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        first_seconds=times[0],
        warm_seconds=warm,
        rate=count / warm,
        peak_mb=peak * (1 if sys.platform == "darwin" else 1024) / 1e6,
        machine=platform.machine(),
        python=platform.python_version(),
        threads=int(os.environ["NUMBA_NUM_THREADS"]),
        versions={
            name: version(name)
            for name in ("numpy", "scipy", "polars", "numba", "llvmlite")
            if name in sys.modules
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", metavar="CASE", help=", ".join(CASES))
    parser.add_argument("--worker", choices=CASES, help=argparse.SUPPRESS)
    args = parser.parse_args()
    os.environ.setdefault("NUMBA_NUM_THREADS", str(min(10, os.cpu_count() or 1)))
    if args.worker:
        print(json.dumps(measure(args.worker), allow_nan=False), flush=True)
    else:
        for case in args.cases or CASES:
            if case not in CASES:
                parser.error(f"Unknown case {case!r}. Choose from {CASES}.")
            subprocess.run([sys.executable, __file__, "--worker", case], check=True)
