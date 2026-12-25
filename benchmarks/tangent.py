"""Compare tangent applications about the identical, fixed six-land state."""

from dataclasses import replace
from statistics import median
from time import perf_counter

import numpy as np
from orthogrid_cylinders import INCREMENT, land, model

import tensyl as ts
from tensyl.shells.analysis._matrix_free import CoupledTangent


def timing(op, v):
    y = op @ v
    times = []
    for _ in range(30):
        start = perf_counter()
        op @ v
        times.append(perf_counter() - start)
    return median(times) * 1000, y


if __name__ == "__main__":
    print("order direct_ms cached_ms setup_ms blocks_MB relative_error")
    base = model(1, "inward", elements=24)
    strip = ts.Land(count=6, width=4.0, section=land(0.10, "inward"))
    load = replace(INCREMENT, axial_force=-1.5e6)
    for n in (12, 24, 48, 72):
        shell = base.with_regions({"wall": (strip,)}).fourier(orders=range(0, n + 1, 6))
        state = shell.solve(load)
        op = CoupledTangent(state, range(n + 1))
        v = np.random.default_rng(0).normal(size=op.shape[0])
        direct, x = timing(op, v)
        op.prepare()
        assert op._action is not None
        op._action.main.H.block_until_ready()
        times = []
        for _ in range(5):
            op._action = None
            t = perf_counter()
            op.prepare()
            assert op._action is not None
            op._action.main.H.block_until_ready()
            op._action.strips[0][1].H.block_until_ready()
            times.append(perf_counter() - t)
        cached, y = timing(op, v)
        print(
            n,
            round(direct, 3),
            round(cached, 3),
            round(1000 * median(times), 3),
            round(op._action.nbytes / 1e6, 2),
            np.linalg.norm(x - y) / np.linalg.norm(x),
        )
