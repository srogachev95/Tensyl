"""Compare high-order equilibrium on the same six-land wall at 1,000 kip.

First times can include Numba compilation. Warm times are medians.
RSS is cumulative process high water including compiler and retained caches.
The largest direct bands are intentionally never allocated.
"""

import argparse
import platform
import resource
import sys
from statistics import median
from time import perf_counter

import numba
import numpy as np
import scipy
from weld_lands import INCREMENT, drawing


def run(orders, *, geometry, elements, repeats):
    print(
        platform.platform(),
        sys.version.split()[0],
        np.__version__,
        scipy.__version__,
        numba.__version__,
    )
    print(
        "solver order unknowns direct_band_MB first_s warm_s its products residual "
        "q_error pickup edge_s22 wider_error rss_MB"
    )
    for k in orders:
        reference = None
        for method in ("direct", "krylov"):
            if k > 192 and method == "direct":
                continue
            m = drawing("inward", elements=elements, order=k)
            layout = m._layout(INCREMENT)
            points = layout.band.size - len(layout.band.fixed)
            storage = layout.band.width * layout.size * 8 / 1.0e6
            times = []
            for _ in range(repeats + 1):
                t = perf_counter()
                state = m.solve(INCREMENT, solver=method, geometry=geometry, tolerance=1.0e-9)
                times.append(perf_counter() - t)
            if method == "direct":
                reference = state._q
            delta = (
                "-"
                if reference is None
                else f"{np.linalg.norm(state._q - reference) / np.linalg.norm(reference):.3g}"
            )
            pickup = state.pickup("wall", u=0.5)["pickup"][0]
            edge = state.at("wall", u=0.5, theta=2 / 107.95, region="land").skin_stress(
                face="inward"
            )[1]
            imbalance = state.equilibrium_error(orders=range(0, k + 13, 6))
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
                1 if sys.platform == "darwin" else 1024
            )
            print(
                method,
                k,
                points,
                round(storage, 2),
                round(times[0], 4),
                round(median(times[1:]), 4),
                state.iterations,
                state.products,
                f"{state.residual:.3g}",
                delta,
                round(pickup, 6),
                round(float(edge), 3),
                round(imbalance, 6),
                round(rss / 1.0e6, 1),
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", action="store_true")
    parser.add_argument("--geometry", choices=("linear", "nonlinear"), default="nonlinear")
    parser.add_argument("--elements", type=int, default=24)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    orders = (24, 96, 192, 384, 768, 1152, 1536) if args.study else (24, 96, 192)
    run(orders, geometry=args.geometry, elements=args.elements, repeats=args.repeats)
