"""Cost of resolving the ends of a short land with angular detail alone.

Run one fixed linear solve per row. Keep the original rounded bond on
the runout and pad. A whole-length sharp trial would introduce an
unphysical derivative release in the uncut wall beyond the runout.
"""

from dataclasses import replace
from time import perf_counter

import numpy as np

from .integration import COARSE, INCREMENT, WIDE, Case, drawing, emit


def trials():
    fits = replace(COARSE, sharp=False)
    patches = ("stock", "left", "right")
    for name, stock, panel, levels in (
        ("parent", 6, 7, (0, 0, 0)),
        ("degree", 8, 9, (0, 0, 0)),
        ("stock", 6, 7, (1, 0, 0)),
        ("stock_twice", 6, 7, (2, 0, 0)),
        ("uniform", 6, 7, (1, 1, 1)),
    ):
        cells = tuple(
            (f"wall/land:0:{patch}", i, j)
            for patch, depth in zip(patches, levels, strict=True)
            for i in range(depth)
            for j in range(2**i)
        )
        yield name, replace(fits, stock=stock, panel=panel, details=cells)


def compare(case, start, end):
    base = drawing(case)
    land = next(iter(base.assembly.region_map.values()))
    base = base.with_regions({"wall": (replace(land, start=start, end=end),)})
    for name, fit in trials():
        record = dict(side=case.side, design=case.design, start=start, end=end, trial=name)
        then = perf_counter()
        try:
            model = base.fourier(range(0, 25, 6), enrichment=fit)
            state = model.solve(INCREMENT, geometry="linear")
            mode = state.linear_buckling(orders=range(25))
            section = state.pickup("wall", u=(start + end) / 2)
            record.update(
                columns=model.width,
                status=mode.status,
                interval=mode.factor_interval,
                balance=mode.equilibrium_residual,
                residual=mode.residual,
                kip=1000 * mode.factor if mode.factor else None,
                pickup=section["pickup"][0],
            )
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            record.update(status="unresolved", diagnostic=str(exc))
        emit(**record, seconds=perf_counter() - then)


if __name__ == "__main__":
    compare(Case(), 0, 0.61)
    compare(Case(), 0.425, 0.575)
    compare(WIDE, 0.25, 0.75)
