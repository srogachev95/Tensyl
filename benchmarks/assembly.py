"""Time repeated sizing of both heads and the barrel. Run from the checkout."""

import platform
import sys
from statistics import median
from time import perf_counter

import numba
import numpy as np
import scipy

import tensyl as ts

wall = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    side="inward",
    stringers=ts.Ribs(width=0.002, pitch=0.100),
    rings=ts.Ribs(width=0.002, pitch=0.150),
    material=ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6),
)

skin = ts.Skin(thickness=0.003, material=wall.material)


def tank(n=8):
    return ts.Assembly(
        {
            "aft": ts.Shell(
                surface=ts.EllipsoidalHead(radius=1.5, depth=0.75, end="start"),
                section=ts.prepare(skin),
                elements=n,
            ),
            "barrel": ts.Shell(
                surface=ts.Cylinder(1.5, 4), section=ts.prepare(wall), elements=2 * n
            ),
            "forward": ts.Shell(
                surface=ts.EllipsoidalHead(radius=1.5, depth=0.75, end="end"),
                section=ts.prepare(skin),
                elements=n,
            ),
        }
    ).prepare()


cases = [ts.Case(name="fill", pressure=30000), ts.Case(name="proof", pressure=60000)]
probes = {
    "end": ts.Probe("barrel", "N11", u=0.0),
    "rib": ts.Probe("barrel", "axial_stress", u=0.1, member="ring", fiber="outward"),
    "head": ts.Probe("aft", "von_mises", u=0.8, fiber="inward"),
}


def population(n, count):
    m = tank(n)
    heads = ts.SkinSweep(skin, thickness=np.linspace(0.002, 0.003, count))
    grids = ts.OrthogridSweep(
        wall,
        skin_thickness=np.linspace(0.0015, 0.0025, count),
        stringer_width=np.linspace(0.002, 0.003, count),
    )
    return m.designs({"aft": heads, "forward": heads, "barrel": grids})


def run(n, count, size):
    t = perf_counter()
    study = population(n, count)
    setup = perf_counter() - t
    t = perf_counter()
    study.solve(cases, probes=probes, size=size, stop=size // 2)
    cold = perf_counter() - t
    times = []
    for _ in range(5):
        t = perf_counter()
        result = study.solve(cases, probes=probes, size=size)
        times.append(perf_counter() - t)
    assert result["converged"].all()
    # Warm the individual solve before measuring. Compare like-for-like
    # quantities over named cases including design reconstruction.
    study.design(0).solve(cases[0])
    ids = np.linspace(0, count - 1, 24, dtype=int)
    check = []
    t = perf_counter()
    for i in ids:
        model = study.design(i)
        for case in cases:
            state = model.solve(case)
            check.append([probe(state) for probe in probes.values()])
    elapsed = perf_counter() - t
    rows = (len(cases) * ids[:, None] + np.arange(len(cases))).ravel()
    table = result.select(*probes).to_numpy()[rows]
    np.testing.assert_allclose(table, check, rtol=2e-10, atol=1.0e-7)
    rate = len(result) / median(times)
    print(
        f"{n * 4} elements, {count} designs x {len(cases)} cases, batch {size}, "
        f"setup {setup:.4f} s, first batch {cold:.3f} s, warm {rate:.0f} pairs/s, "
        f"individual {len(check) / elapsed:.0f} pairs/s"
    )
    print(
        f"max residual {result['residual'].max():.3g}, "
        f"max relative replay difference {np.max(abs(table / check - 1)):.3g}, "
        f"result table {result.estimated_size() / 2**20:.3f} MiB"
    )
    if sys.platform in ("darwin", "linux"):
        import resource

        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(f"process peak {rss / (2**20 if sys.platform == 'darwin' else 2**10):.1f} MiB")


def resolution():
    """Repeat an external-pressure false negative under independent mesh refinement."""
    cases = [ts.Case(name="vacuum", pressure=-40_000), ts.Case(name="proof", pressure=110_000)]
    for n in (12, 24, 40, 60, 80):
        study = population(n, 6)
        orders = range(81)
        timings = []
        for _ in range(4):
            start = perf_counter()
            checks = study.solve(cases, probes=probes, size=6, orders=orders)
            timings.append(perf_counter() - start)
        row = checks.row(0, named=True)
        assert checks["converged"].all()
        comparison = study.design(0).solve(cases[0]).stability(orders=orders)
        assert list(comparison.nonpositive) == row["nonpositive_orders"]
        print(
            f"{4 * n} elements, orders 0 through 80, "
            f"{len(checks) / median(timings[1:]):.0f} pairs/s, first vacuum residual "
            f"{row['residual']:.3g}, nonpositive {row['nonpositive_orders']}"
        )


if __name__ == "__main__":
    print(
        platform.platform(),
        platform.python_version(),
        "NumPy",
        np.__version__,
        "SciPy",
        scipy.__version__,
        "Numba",
        numba.__version__,
        numba.get_num_threads(),
    )
    run(8, 256, 64)
    run(40, 64, 32)
    resolution()
