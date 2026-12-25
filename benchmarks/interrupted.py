"""Full-circle gap displacement. Use with validation/scripts/stage_reference.py --gaps."""

from __future__ import annotations

import json
import resource
from math import pi
from time import perf_counter

import numpy as np

from tensyl.study.drawing import Drawing


def cylinders(n, m):
    part = dict(surface=dict(kind="cylinder", length=1.0, radius=1.0), wall="sheet", elements=m)
    return Drawing.model_validate(
        dict(
            format="tensyl.study/v2",
            id="gaps",
            units="SI",
            parts={"a": part, "b": part},
            angles=n,
            materials={"alloy": dict(properties=dict(E=70e9, nu=0.3))},
            walls={"sheet": dict(kind="skin", material="alloy", dimensions={"thickness": 0.01})},
            rings={
                "rim": dict(
                    sides=["a.end", "b.start"],
                    attachments={"b.start": {"pads": dict(span=4 * pi / 9, angle=pi / 4, count=4)}},
                )
            },
            supports={"a.start": "clamped"},
            actions={
                "pull": dict(at="b.end", components=[1000.0, 0.0, 0.0, 0.0], measure="total"),
                "bend": dict(
                    at="b.end",
                    components=[800.0 / (2 * pi), 0.0, 0.0, 0.0],
                    order=1,
                    measure="per_radian",
                ),
            },
        )
    )


if __name__ == "__main__":
    for n, m, levels in [(16, 4, 0), (36, 8, 0), (36, 8, 1), (36, 8, 2), (36, 8, 3), (36, 8, 4)]:
        t = perf_counter()
        drawing = cylinders(n, m)
        drawing.edge_levels = levels
        model = drawing.prepare()
        engine = model.engine
        zero = np.zeros(engine.coordinates.size)
        results = []
        for loads in ({"pull": 1.0}, {"pull": 1.0, "bend": 1.0}):
            engine.control(loads, {}, model.temperature(None))
            q, _, err = engine.equilibrium(zero, True)
            data = engine.connections(q)["b.start"]
            results.append(
                dict(
                    axial=[row["force"][0] for row in data["arcs"]],
                    jump=data["samples"][0]["relative"][0],
                    residual=err,
                    seconds=perf_counter() - t,
                )
            )
            t = perf_counter()
        print(
            json.dumps(
                dict(
                    n=n,
                    m=m,
                    edge_levels=levels,
                    free=len(q),
                    runs=results,
                    peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                )
            ),
            flush=True,
        )
