"""How far past the pad should the displacement field extend?

Activate successively larger sets of the same cubic Hermite functions.
Check the work transmitted across each artificial boundary with the
two element forces there. The physical strip never moves in this test.
"""

import numpy as np

from .moving import PROFILES, Strip, assemble, blocks_for, displacement, loading, prepare
from .study import emit

CASES = {
    "runout": ((0.0, 0.625), 0.5),
    "pad": ((0.4375, 0.5625), 0.5),
    "remote": ((0.1875, 0.3125), 0.875),
}


def limits(stations, span, n, smooth):
    """Give each local column zero value and slope at both artificial cuts."""
    start, end = span
    if start not in stations or end not in stations or start >= end:
        raise ValueError("Fit both ends of the local field to nodes.")
    active = np.repeat((stations > start) & (stations < end), 6)
    keep = active[:, None] | (np.arange(n) < smooth)
    keep[:6] = False
    keep[-6:] = False
    keep[-6, 0] = True
    return np.flatnonzero(keep)


def transfer(ids, blocks, q, i):
    """Apply the shared nodal displacement to the element forces on each side."""
    step = ids.shape[1] // 2
    left = q[ids[i - 1]]
    right = q[ids[i]]
    return (
        2
        * np.pi
        * np.array(
            [
                left[step:] @ (blocks[i - 1, step:] @ left),
                -right[:step] @ (blocks[i, :step] @ right),
            ]
        )
    )


def study(name, elements, bands=4, degree=8):
    extent, station = CASES[name]
    strip = Strip()
    base = prepare(PROFILES["growing"], elements)
    stations = base.assembly.parts["wall"].stations
    path, points = "moving", 6 * bands
    ids, blocks = blocks_for(
        base, strip, extent=extent, path=path, degree=degree, bands=bands, points=points
    )
    K = assemble(ids, blocks)
    force = loading(base, strip, degree, bands, points, station, path=path, dtype=K.dtype)
    n, smooth = 2 * bands + degree - 2, 2 * bands + 1
    full = limits(stations, (0.0, 1.0), n, smooth)
    ref = displacement(K, force, full)
    fourier = full[full % n < smooth]
    baseline = 2 * np.pi * (displacement(K, force, fourier) @ force)
    work = 2 * np.pi * (ref @ force)
    spans = [(max(0, extent[0] - x), min(1, extent[1] + x)) for x in (0, 1 / 16, 1 / 8, 1 / 4, 1)]
    previous = baseline
    for span in spans:
        free = limits(stations, span, n, smooth)
        q = displacement(K, force, free)
        residual = K @ q - force
        applied = 2 * np.pi * (q @ force)
        omitted = 2 * np.pi * ((q - ref) @ (K @ (q - ref)))
        if applied < previous - 1e-7 or abs(work - applied - omitted) > 1e-7:
            raise ArithmeticError("Nested work or Galerkin identity failed.")
        previous = applied
        cuts = []
        for edge in span:
            if 0 < edge < 1:
                i = np.searchsorted(stations, edge)
                if edge == station:
                    raise ValueError("Choose an unloaded cut to test work transfer.")
                transmitted = transfer(ids, blocks, q, i)
                exact = transfer(ids, blocks, ref, i)
                cuts.append(dict(u=edge, sides=transmitted.tolist(), full=exact.tolist()))
        yield dict(
            name=name,
            elements=elements,
            bands=bands,
            degree=degree,
            extent=extent,
            load=station,
            span=span,
            cuts=cuts,
            coordinates=len(free),
            full_coordinates=len(full),
            work=applied,
            full_work=work,
            fourier_work=baseline,
            omitted=omitted,
            shortening=-q[-6 * n],
            full_shortening=-ref[-6 * n],
            axial_start=2 * np.pi * (residual[0] + force[0]),
            balance=np.linalg.norm(residual[free]) / np.linalg.norm(force[free]),
        )


if __name__ == "__main__":
    for name in CASES:
        for elements, bands in ((32, 4), (64, 4), (128, 4), (128, 6)):
            for row in study(name, elements, bands):
                emit(**row)
