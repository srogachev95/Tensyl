"""Cold and warm service costs on a wet stage. Run one variant per process."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import subprocess
from statistics import median
from time import perf_counter

import numpy as np

import tensyl as ts
from tensyl import study


def specimen(variant, order, enrichment):
    """The same two prescribed liquid levels and integrated axial load in every variant."""
    spec = study.parse(study.example("patterned"))
    stage = spec.stage
    stage.enrichment = enrichment
    lower = next(p for p in spec.parts if p.name == "lower")
    load = stage.cases["ascent"].loads[0]
    if variant != "single":
        load.pattern = None
        stage.rings["mount"].attachments = {}
    if variant == "uniform":
        lower.regions = {}
    stage.orders = (
        [0] if variant == "uniform" else list(range(0, order + 1, 6 if variant == "seams" else 1))
    )
    return spec


def run(variant, order, repeat, capability, enrichment="off"):
    spec = specimen(variant, order, enrichment)
    load = spec.stage.cases["ascent"].loads[0]
    start = perf_counter()
    bound = study.prepare(spec)
    model = bound.model
    case = bound.cases["ascent"]
    loads = bound.loads["ascent"]
    prep = perf_counter() - start
    times = []
    for _ in range(repeat + 1):
        t = perf_counter()
        s = model.solve(case, loads=loads)
        times.append(perf_counter() - t)
    T, _ = model.coordinates.restriction(model.space.constraints, model.boundary.check(case))
    mass = model.assembly.mass + sum(case.masses.values()) + sum(v.mass for v in s.liquids.values())
    total = s.connection("skirt.start").reaction[0, 0] * 2 * np.pi
    expected = mass * case.acceleration - load.axial
    if not np.isclose(total, expected, rtol=1e-7):
        raise ArithmeticError("The signed axial reaction does not balance the wet stage.")
    receipt = dict(
        variant=variant,
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        enrichment=enrichment,
        columns=model.width,
        quadrature=len(model.space.theta),
        input_sha256=hashlib.sha256(spec.yaml().encode()).hexdigest(),
        host=platform.machine(),
        orders=model.orders,
        free=T.shape[1],
        prepare=prep,
        first=times[0],
        warm_median=median(times[1:]),
        repeat=repeat,
        residual=s.residual,
        reaction=float(total),
        expected=float(expected),
        hoop=bound.probes["hoop"](s),
    )
    if capability:
        t = perf_counter()
        test = ts.DeltaPressure(target="dome", through=-5.0e4, reaction="skirt.start")
        limit = model.capability(
            test, preload=case, preload_loads=loads, orders=range(order + 1), steps=2
        )
        receipt.update(
            path_seconds=perf_counter() - t,
            path_status=limit.status,
            load=limit.critical if limit.critical is not None else limit.bound,
            diagnostic=limit.diagnostic,
        )
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    receipt["peak_bytes"] = rss if platform.system() == "Darwin" else rss * 1024
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant", choices=("uniform", "seams", "single"))
    parser.add_argument("--repeat", type=int, default=2)
    parser.add_argument("--order", type=int, default=6)
    parser.add_argument("--capability", action="store_true")
    parser.add_argument("--enrichment", choices=("off", "fixed", "auto"), default="off")
    args = parser.parse_args()
    if args.order < 6 or args.repeat < 1 or args.order % 6:
        parser.error("Use a positive repeat count and an order divisible by six.")
    print(
        json.dumps(
            run(args.variant, args.order, args.repeat, args.capability, args.enrichment),
            allow_nan=False,
        )
    )
