"""Time a population of orthogrids and recheck a subset as individual sections."""

import platform
from statistics import median
from time import perf_counter

import numpy as np

import tensyl as ts


def study(count: int) -> ts.Wall:
    wall = ts.orthogrid(
        skin=0.002,
        total_height=0.027,
        stringers=ts.Rib(width=0.002, pitch=0.100),
        rings=ts.Rib(width=0.002, pitch=0.150),
        material=ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700),
        side="inward",
    )
    rng = np.random.default_rng(91)
    t = rng.uniform(0.0015, 0.003, count)
    return wall.resize(
        skin_thickness=t,
        web_height=rng.uniform(0.018, 0.035, count) - t,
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
        wall = sweep.take(np.arange(sweep.shape[0]))
        return dict(areal_mass=wall.areal_mass, D11=wall.D[..., 0, 0])

    def envelope():
        return sweep.solve(membrane_force=loads, moment=[0, 0, 0])

    results = screen()
    cases = envelope()
    assert sweep.valid.all()
    start = perf_counter()
    samples = [sweep.take(i) for i in range(1000)]
    print(f"1,000 individual analytical preparations {1000 * (perf_counter() - start):.3f} ms")
    forces = cases.rib_forces().axial
    for i, section in enumerate(samples):
        np.testing.assert_allclose(results["D11"][i], section.D[0, 0], rtol=1.0e-13)
        np.testing.assert_allclose(results["areal_mass"][i], section.areal_mass, rtol=1.0e-13)
        check = section.solve(membrane_force=loads, moment=[0, 0, 0])
        np.testing.assert_allclose(forces[i], check.rib_forces().axial, rtol=1.0e-10, atol=1.0e-9)
    for fn in (screen, envelope):
        runs = []
        for _ in range(9):
            start = perf_counter()
            fn()
            runs.append(perf_counter() - start)
        print(
            f"{fn.__name__} {median(runs) * 1000:.3f} ms for {sweep.shape[0]:,} designs,"
            f" {sweep.shape[0] / median(runs):,.0f} designs/s"
        )


if __name__ == "__main__":
    run()
