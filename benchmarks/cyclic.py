"""Compare all-order and cyclic searches on one equilibrium at a time.

Use the Design 1 dimensions and six weld lands from NASA/TM-2010-216876
Tables 2.1 and 6.2. The compressions here exercise mode competition.
These are ideal shell work ratios, not published critical loads.
"""

import argparse
import platform
from dataclasses import replace
from statistics import median
from time import perf_counter

import numba
import numpy as np
import scipy
from weld_lands import INCREMENT, drawing


def timed(call, count):
    ticks = []
    for _ in range(count + 1):
        start = perf_counter()
        result = call()
        ticks.append(perf_counter() - start)
    return result, ticks[0], median(ticks[1:])


def compare(elements, order, side, factor, *, count=3):
    model = drawing(side, elements=elements, order=order)
    case = replace(INCREMENT, axial_force=INCREMENT.axial_force * factor)
    state = model.solve(case, solver="krylov", steps=3, tolerance=1e-9)
    orders = tuple(range(order + 1))
    split, t0, t = timed(lambda: state.cyclic_stability(orders=orders), count)
    full, f0, f = timed(lambda: state.stability(orders=orders, angles=6 * split.angles), count)
    sizes = [len(mode._direction) for mode in split.modes.values()]
    assert sum(sizes) == len(full._direction)
    assert np.isclose(split.governing.ratio, full.ratio, rtol=1e-7, atol=1e-8)
    print(f"{side}  {elements=}  {order=}  {factor=:.2f} million lbf")
    print("unknowns", sum(sizes), "largest family", max(sizes))
    print("first and warm seconds")
    print(f"cyclic {t0:.4f}  {t:.4f}  full {f0:.4f}  {f:.4f}  speedup {f / t:.2f}")
    print("difference", split.governing.ratio - full.ratio)
    print(
        split.table().select(
            "family", "dominant_order", "ratio", "residual", "products", "governing"
        )
    )
    print(
        "additional equilibrium residual",
        state.equilibrium_error(orders=range(0, order + 13, 6)),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", action="store_true")
    options = parser.parse_args()
    print(
        platform.platform(),
        platform.python_version(),
        numba.__version__,
        np.__version__,
        scipy.__version__,
    )
    if options.study:
        compare(12, 24, "inward", 2)
    compare(24, 48, "inward", 2)
    if options.study:
        for order in (96, 144):
            compare(24, order, "outward", 3.7)
