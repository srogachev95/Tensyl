"""Reproduce the land gauges and NASA/TM-2010-216876 drawing matrix.

Run uv run python benchmarks/enriched_lands.py > results.jsonl.
Each prediction is a fixed-order diagnostic in kip. No convergence
decision follows from a single equilibrium and stability calculation.
"""

from __future__ import annotations

import json
import resource
import subprocess
import sys
from time import perf_counter

from weld_lands import INCREMENT, drawing, model, specimens

from tensyl.shells.analysis.accuracy import evidence


def drawings():
    for order in (24, 48):
        for t in (0.325, 0.2, 0.25, 0.3, 0.35, 0.4):
            yield 1, "inward", 4.0, t, 0.0, 2693 if t == 0.325 else None, order
        yield 1, "outward", 4.0, 0.325, 0.0, 4077, order
    for d, side, width, t, e, ref in specimens(True):
        if d != 1 or width != 4.0 or e != 0:
            yield d, side, width, t, e, ref, 48 if width else 60


def evaluate(spec):
    d, side, width, t, e, ref, n = spec
    if width:
        plain = drawing(side, design=d, order=n, width=width, thickness=t, eccentricity=e)
        prepared = plain.base.fourier(orders=plain.orders, enrichment="fixed")
    else:
        prepared = model(d, side, elements=24)
    state = prepared.solve(INCREMENT, geometry="linear")
    mode = state.linear_buckling(orders=range(n + 1), max_iterations=6000)
    record = dict(
        estimate=1000 / mode.reciprocal,
        order=mode.dominant_order,
        status=mode.status,
        residual=mode.residual,
        products=mode.products,
        dofs=state._q.size,
        edge_fraction=mode.edge_fraction,
    )
    if width:
        check = evidence(state, tuple(range(0, n * 3 // 2 + 1, 6)))
        record.update(
            basis=check["basis"],
            checked=check["checked"],
            pickup=float(state.pickup("wall", u=0.5)["pickup"][0]),
            **{k: check[k] for k in ("balance", "motion", "force", "work")},
        )
    return record


if __name__ == "__main__":
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    for spec in drawings():
        row = dict(
            zip(
                ("design", "side", "width", "thickness", "eccentricity", "NASA", "cutoff"),
                spec,
                strict=True,
            )
        )
        start = perf_counter()
        try:
            row.update(evaluate(spec))
        except (RuntimeError, ArithmeticError, ValueError) as exc:
            row.update(status="unresolved", diagnostic=str(exc))
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        row.update(
            revision=sha,
            elements=24,
            seconds=perf_counter() - start,
            peak_bytes=rss if sys.platform == "darwin" else 1024 * rss,
        )
        print(json.dumps(row, allow_nan=False, default=float), flush=True)
