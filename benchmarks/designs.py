"""Time a population of orthogrids and recheck a subset as individual sections."""

import platform
from statistics import median
from time import perf_counter

import numpy as np

import tensyl as ts


def study(count: int) -> ts.OrthogridSweep:
    wall = ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.027,
        stringers=ts.Ribs(width=0.002, pitch=0.100),
        rings=ts.Ribs(width=0.002, pitch=0.150),
        material=ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700),
        side="inward",
    )
    rng = np.random.default_rng(91)
    return ts.OrthogridSweep(
        wall,
        skin_thickness=rng.uniform(0.0015, 0.003, count),
        total_height=rng.uniform(0.018, 0.035, count),
        stringer_pitch=rng.uniform(0.08, 0.12, count),
        ring_pitch=rng.uniform(0.12, 0.19, count),
    )


def run():
    print(platform.platform(), platform.python_version(), "NumPy", np.__version__)
    start = perf_counter()
    sweep = study(100_000)
    print(f"Population setup {1000 * (perf_counter() - start):.3f} ms")
    loads = [[-100_000, 0, 0], [-50_000, 25_000, 12_000]]

    def screen():
        return sweep.columns("areal_mass", "D11")

    def envelope():
        return sweep.solve(membrane_force=loads, moment=[0, 0, 0])

    results = screen()
    cases = envelope()
    assert cases.valid.all()
    start = perf_counter()
    samples = [ts.prepare(sweep.design(i)) for i in range(1000)]
    print(f"1,000 individual analytical preparations {1000 * (perf_counter() - start):.3f} ms")
    for i, section in enumerate(samples):
        np.testing.assert_allclose(results["D11"][i], section.D[0, 0], rtol=1.0e-13)
        np.testing.assert_allclose(results["areal_mass"][i], section.areal_mass, rtol=1.0e-13)
        check = section.solve(membrane_force=loads, moment=[0, 0, 0])
        np.testing.assert_allclose(
            cases.axial_force[i], check.recover().axial_force, rtol=1.0e-10, atol=1.0e-9
        )
    for fn in (screen, envelope):
        runs = []
        for _ in range(9):
            start = perf_counter()
            fn()
            runs.append(perf_counter() - start)
        print(
            f"{fn.__name__} {median(runs) * 1000:.3f} ms for {len(sweep):,} designs,"
            f" {len(sweep) / median(runs):,.0f} designs/s"
        )


if __name__ == "__main__":
    run()
