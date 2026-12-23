"""Refine the wall and retained harmonics separately under a fixed end moment."""

from statistics import median
from time import perf_counter

import numpy as np

import tensyl as ts


def main():
    section = ts.prepare(ts.Skin(thickness=0.010, material=ts.IsotropicMaterial(70e9, 0.33)))
    case = ts.Case(name="cantilever")
    load = ts.BendingMoment(moment=3e6)
    print("elements max_order angles min_N11 ovalization cold_s warm_s")
    for elements, n, angles in [
        (40, 1, 5),
        (40, 2, 9),
        (40, 3, 13),
        (40, 4, 17),
        (80, 4, 17),
        (80, 4, 33),
        (80, 6, 25),
    ]:
        part = ts.Shell(surface=ts.Cylinder(2.0, 16.0), section=section, elements=elements)
        base = ts.Assembly({"barrel": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
        model = base.fourier(orders=range(n + 1), angles=angles)
        times = []
        for _ in range(6):
            t = perf_counter()
            r = model.solve(case, loads=[load])
            times.append(perf_counter() - t)
        theta = np.arange(360) * np.pi / 180
        state = r.at("barrel", u=0.5, theta=theta)
        oval = abs(r.amplitude(2)[-1, 1]) if n >= 2 else None
        print(
            elements, n, angles, state.membrane_force[:, 0].min(), oval, times[0], median(times[1:])
        )


if __name__ == "__main__":
    main()
