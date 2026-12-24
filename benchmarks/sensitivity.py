"""Derivatives at a joint under step and mesh refinement, using SI units."""

import runpy
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

EXAMPLE = Path(__file__).resolve().parents[1] / "docs/examples/scripts/sensitivity.py"


def main():
    setup = runpy.run_path(str(EXAMPLE))
    model = setup["model"]
    case = setup["case"]
    targets = setup["targets"]
    variables = setup["variables"]
    key = "tube.total_height"
    j = variables.index(key)
    for factor in (1, 2, 4, 8, 16, 32):
        m = model if factor == 1 else model.refine(factor)
        state = m.solve(case, tolerance=1e-10)
        g = state.linearize(targets, wrt=variables)
        elapsed = []
        for _ in range(9):
            start = perf_counter()
            state.linearize(targets, wrt=variables)
            elapsed.append(perf_counter() - start)
        print(
            f"{32 * factor} elements, warm {median(elapsed) * 1e3:.2f} ms, "
            f"direct {g.direct[0, j]:.7g}, redistribution {g.redistribution[0, j]:.7g}, "
            f"total {g.jacobian[0, j]:.7g}"
        )
        for step in (1e-3, 1e-4, 1e-5):
            x = g.inputs[j]
            h = step * x
            stress = [
                targets["tip"](m.resize({key: x + i * h}).solve(case, tolerance=1e-10))
                for i in (-1, 1)
            ]
            error = (stress[1] - stress[0]) / (2 * h) / g.jacobian[0, j] - 1.0
            if not np.isfinite(error) or abs(error) > 1e-4:
                raise ArithmeticError(
                    f"Unresolved derivative at relative step {step}, error {error}"
                )
            print(f"  relative step {step:g}, relative difference {error:.3g}")

    graded = model.remesh(cluster={"base": "end", "tube": "start"})
    for level in (1, 2, 4, 8, 16):
        m = graded if level == 1 else graded.refine(level)
        g = m.solve(case).linearize(targets, wrt=key)
        print(
            f"{32 * level} elements clustered at joint, tip {g.values[0]:.8g}, "
            f"height derivative {g.jacobian[0, 0]:.8g}, residual {g.residual:.3g}"
        )


if __name__ == "__main__":
    main()
