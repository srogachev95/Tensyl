"""Check the regular Tensyl solve and mode search against the research assembly."""

import json
from statistics import median
from time import perf_counter

import tensyl as ts
from benchmarks.orthogrid_cylinders import INCREMENT, land, model


def measure(side, kind, order, repeats=3):
    wall = model(1, side, elements=24)
    strip = ts.Land(section=land(0.1, side), count=6, width=4.0)
    prepared = wall.with_regions({"wall": (strip,)}).fourier(
        orders=range(0, order + 1, 6), enrichment="fixed" if kind == "fixed" else "off"
    )
    trials = []
    for _ in range(repeats + 1):
        start = perf_counter()
        state = prepared.solve(INCREMENT, geometry="linear")
        mode = state.linear_buckling(orders=range(order + 1), max_iterations=6000)
        trials.append(perf_counter() - start)
        if mode.factor is None:
            raise ArithmeticError(f"Unresolved mode at order {order}, {mode.status}")
    return dict(
        side=side,
        kind=kind,
        order=order,
        status=mode.status,
        kip=1000 * mode.factor,
        dominant=mode.dominant_order,
        residual=mode.residual,
        first_s=trials[0],
        warm_s=trials[1:],
        median_s=median(trials[1:]),
    )


if __name__ == "__main__":
    for side in ("inward", "outward"):
        for kind, order in (("plain", 24), ("fixed", 24), ("fixed", 48)):
            try:
                row = measure(side, kind, order)
            except (RuntimeError, ArithmeticError, ValueError) as exc:
                row = dict(
                    side=side, kind=kind, order=order, status="unresolved", diagnostic=str(exc)
                )
            print(json.dumps(row, allow_nan=False, default=float), flush=True)
