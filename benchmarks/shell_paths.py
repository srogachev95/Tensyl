"""Time the README tank after compilation, including a batched wall population."""

import argparse
from statistics import median
from time import perf_counter

import numpy as np

import tensyl as ts
from tensyl import study


def measure(operation, repetitions):
    result = operation()
    elapsed = []
    for _ in range(repetitions):
        start = perf_counter()
        result = operation()
        elapsed.append(1000 * (perf_counter() - start))
    return result, median(elapsed)


def benchmark(model, name):
    grid = model.assembly.parts["barrel"].wall
    sweep = model.sweep(
        {
            "barrel": grid.resize(
                skin_thickness=np.linspace(0.002, 0.0022, 16),
                web_height=np.asarray(grid.height) - np.asarray(np.linspace(0.002, 0.0022, 16)),
            )
        }
    )
    fill = ts.Case(name="fill", pressure=80_000)
    vacuum = ts.Case(name="vacuum", pressure=-80_000)
    hoop = ts.Probe("barrel", "N22", u=0.5)
    solution, solve_ms = measure(lambda: model.solve(fill), 25)
    rows, sweep_ms = measure(lambda: sweep.solve(fill, probes={"N": hoop}), 9)
    limit, search_ms = measure(
        lambda: model.buckling(vacuum, orders=range(9), intervals=4, tolerance=1e-8), 7
    )
    assert len(rows) == 16
    assert limit.order == 5
    np.testing.assert_allclose(rows["N"][0], hoop(solution), rtol=1e-6)
    print(f"{name}   {solve_ms:.3f}   {sweep_ms:.3f}   {search_ms:.3f}   {limit.factor:.9f}")
    return limit.factor


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chain-only", action="store_true")
    args = parser.parse_args()
    chain = study.prepare(study.parse(study.example("tank"))).base
    print("layout   solve_ms   sweep_16_ms   buckling_ms   factor")
    reference = benchmark(chain, "chain")
    if not args.chain_only:
        parts = chain.assembly.parts
        rings = {
            "base": ts.Ring("aft.end", "barrel.start"),
            "top": ts.Ring("barrel.end", "forward.start"),
        }
        drawing = ts.Assembly(parts, rings=rings, cavities={"tank": ts.Cavity(*parts)})
        compiled = drawing.prepare(shared_nodes=True)
        assert benchmark(compiled, "shared") == reference
