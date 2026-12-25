"""Compare with the separate S8R gapped_buckling case at 10 MN compression."""

from __future__ import annotations

import json
from time import perf_counter

import numpy as np
from interrupted import cylinders

from tensyl import study
from tensyl.study.drawing.basis import frame, hoop


def radial_order(m, mode, side):
    """Resample the full radial trace at uniform angles before identifying its order."""
    raw = m.engine.coordinates.apply(mode, linear=True)[0].reshape(-1, 12)
    t = np.arange(720) * np.pi / 360
    values = []
    edges = m.edges[m.sides[side]]
    for j, nodes in sorted(edges.items()):
        a, b = m.theta[j : j + 2]
        points = t[(t >= a) & (t < b)]
        xyz = hoop(a, b, points)[0] @ raw[nodes, :6].reshape(4, 3)
        values.extend(np.sum(xyz * frame(points)[:, 1], axis=1))
    return int(np.argmax(abs(np.fft.rfft(values))))


if __name__ == "__main__":
    for n, s, levels in [(16, 4, 0), (36, 8, 0), (36, 8, 1), (36, 8, 2)]:
        start = perf_counter()
        data = cylinders(n, s).model_dump()
        data.update(
            edge_levels=levels,
            cases=dict(compress=dict(actions={"pull": -10000.0}, geometry="linear", buckling=True)),
        )
        m = study.parse(data).prepare()
        run = m.solve("compress")
        print(
            json.dumps(
                dict(
                    n=n,
                    m=s,
                    levels=levels,
                    seconds=perf_counter() - start,
                    prediction=run.report["prediction"],
                    orders={k: radial_order(m, run.mode, k) for k in ("a.end", "b.start", "b.end")},
                )
            ),
            flush=True,
        )
