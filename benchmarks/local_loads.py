"""Measure the cost and error of screening many load cases on one orthogrid."""

import platform
from statistics import median
from time import perf_counter

import numpy as np
import scipy

import tensyl as ts


def main():
    print(
        platform.platform(),
        platform.python_version(),
        "NumPy",
        np.__version__,
        "SciPy",
        scipy.__version__,
    )
    wall = ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.027,
        stringers=ts.Ribs(width=0.002, pitch=0.1),
        rings=ts.Ribs(width=0.002, pitch=0.15),
        material=ts.IsotropicMaterial(70e9, 0.33),
        side="inward",
    )
    start = perf_counter()
    section = ts.prepare(wall, model="periodic", spans=(9, 5, 3))
    local = section.prepare_local(support="grid_lines")
    print(f"Periodic cell {(perf_counter() - start) * 1e3:.2f} ms")
    start = perf_counter()
    reduced = local.reduce()
    setup = perf_counter() - start
    print(f"Operators and Ritz bases {setup * 1e3:.1f} ms, ranks {reduced.ranks}")
    loads = 1e5 * np.array(
        [
            [-1, -0.3, 0.25],
            [-1, 0.3, -0.12],
            [-0.1, -0.8, 0.25],
            [-0.6, -0.6, 0.5],
            [-1, 0.05, 0.2],
            [-1, 0.05, 0.2],
            [-0.2, -0.1, -0.8],
            [-0.85, 0.2, 0.55],
        ]
    )
    curvature = np.zeros_like(loads)
    curvature[4:6, 0] = [0.005, -0.005]
    states = section.solve(membrane_force=loads, curvature=curvature)
    start = perf_counter()
    direct = np.array([local.solve(states[i]).factor for i in range(len(loads))])
    direct_time = perf_counter() - start
    estimate = reduced.screen(states)
    excess = estimate.factors / direct - 1
    assert np.all(excess >= -1.0e-8) and np.all(excess < 0.001)
    worst = estimate.audit(int(np.argmax(excess)))
    print(f"Direct, eight directions {1e3 * direct_time:.1f} ms")
    print(f"Largest excess {excess.max():.5%}, full residual at this Ritz mode {worst.residual}")
    for n in (8, 1024):
        rng = np.random.default_rng(76)
        batch = section.solve(
            membrane_force=1e5 * rng.uniform([-1, -1, -0.7], [-0.3, 0.1, 0.7], size=(n, 3)),
            curvature=[0, 0, 0],
        )
        timings = []
        for _ in range(5):
            start = perf_counter()
            report = reduced.screen(batch)
            timings.append(perf_counter() - start)
        assert np.all(np.isfinite(report.factors))
        elapsed = median(timings)
        print(f"{n:,} screened rows in {elapsed * 1e3:.3f} ms ({n / elapsed:,.0f}/s)")
    saving = direct_time / 8 - elapsed / 1024
    if saving > 0:
        print(f"Estimated break-even {setup / saving:.1f} cases against warm direct solves")


if __name__ == "__main__":
    main()
