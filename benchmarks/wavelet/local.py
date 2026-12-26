"""Full-circle cross-check using Tensyl's fitted Cartesian Hermite elements.

The drawing solver's usual stability prediction differentiates the whole tangent.
Here we impose the same end motion and form just the initial-stress contribution,
so the angular representation can be compared on the same linear problem.
"""

from time import perf_counter

import numpy as np
from scipy.sparse import coo_matrix

from benchmarks.orthogrid_cylinders import DIMENSIONS
from tensyl.shells.system.spans import scatter
from tensyl.study.drawing import Drawing
from tensyl.study.drawing.history import spectrum
from tensyl.study.drawing.mechanics import _law, step

from .study import SIDES, Case, emit

INCH = 0.0254
LBF = 4.4482216152605


def local_model(side, n, levels, ne=24):
    return graded(Case(side, elements=ne), n, levels)


def graded(case, n, levels):
    """Rebuild a landed cylinder in SI on the full Cartesian circle."""
    if case.uniform:
        raise ValueError("Supply a drawing with a land.")
    t, h, p, q = DIMENSIONS[case.design - 1]
    r = (108 - t / 2) * INCH
    sign = 1 if case.side == "inward" else -1
    offset = -sign * (case.thickness - t) * (0.5 - case.eccentricity)
    skin = dict(kind="sheet", material="al", thickness=t * INCH)
    web = dict(
        kind="grid",
        material="al",
        height=(h - t) * INCH,
        ribs=[
            dict(name="stringer", width=t * INCH, pitch=q * INCH),
            dict(name="ring", width=t * INCH, pitch=p * INCH, angle=np.pi / 2),
        ],
    )
    return Drawing.model_validate(
        dict(
            format="tensyl.study/v2",
            id="welds",
            units="SI",
            angles=n,
            edge_levels=levels,
            quadrature=5,
            materials={"al": dict(properties=dict(E=11.0e6 * LBF / INCH**2, nu=0.33))},
            walls={
                "grid": dict(layers=[web, skin] if case.side == "inward" else [skin, web]),
                "stock": dict(
                    layers=[dict(kind="sheet", material="al", thickness=case.thickness * INCH)],
                    offset=offset * INCH,
                ),
            },
            parts={
                "wall": dict(
                    surface=dict(kind="cylinder", length=162 * INCH, radius=r),
                    wall="grid",
                    elements=case.elements,
                    bands={
                        "land": dict(
                            count=6, span=case.width * INCH / r, wall="stock", angle=np.pi / 6
                        )
                    },
                )
            },
            supports={"wall.start": "clamped", "wall.end": "free"},
        )
    ).prepare()


def restriction(c):
    """Leave the end ring one axial translation. Clamp its other seven coordinates."""
    loaded = c.lines["wall.end"]
    free = np.setdiff1d(np.arange(c.size), loaded.ravel())
    row = np.r_[free, loaded[:, 0]]
    col = np.r_[np.arange(len(free)), np.full(len(loaded), len(free))]
    return coo_matrix(
        (np.ones_like(row, dtype=float), (row, col)), shape=(c.size, len(free) + 1)
    ).tocsc()


def initial(engine, q, T):
    """Hold the resultants fixed in the second variation at zero displacement."""
    m = engine.model
    s = np.einsum("pij,pj->pi", engine.section.abd, engine.strains(True))
    blocks = np.zeros((len(m.cells), 48, 48))
    for start in range(0, len(s), 1024):
        ix = slice(start, start + 1024)
        B = engine.B[ix]
        _, H = _law(
            np.zeros((len(B), 18)),
            m.reference[ix],
            np.zeros_like(engine.section.abd[ix]),
            -s[ix],
            engine.pressure[ix],
        )
        np.add.at(blocks, m.cell[ix], (B.swapaxes(1, 2) * m.weight[ix, None, None]) @ H @ B)
    _, D = engine.coordinates.apply(q, linear=True)
    D = D @ T
    G = D.T @ scatter(engine.indices, blocks, D.shape[0]) @ D
    return ((G + G.T) * 0.5).tocsc()


def local_solve(m):
    start = perf_counter()
    e = m.engine
    e.control({}, {}, m.temperature(None))
    T = restriction(e.coordinates)
    K = (T.T @ e.evaluate(np.zeros(T.shape[0]), linear=True)[1] @ T).tocsc()
    f = np.zeros(T.shape[1])
    f[-1] = -1.0e6 * LBF
    p = step(K, -f)
    q = T @ p
    residual, _ = e.evaluate(q, linear=True)
    balance = np.linalg.norm(T.T @ residual - f) / abs(f[-1])
    reaction = e.reactions()["wall.start"][0] / LBF / 1000
    if balance > 1e-7 or abs(reaction - 1000) > 1e-4:
        raise ArithmeticError("Check the axial restraint and support reaction.")
    root, _, err = spectrum(-initial(e, q, T), K, "LA")
    if root <= 0:
        raise ArithmeticError("No positive load.")
    return dict(
        elements=len(m.bounds["wall"]) - 1,
        sectors=len(m.theta) - 1,
        dofs=len(p),
        kip=1000 / root,
        balance=balance,
        reaction_kip=reaction,
        shortening=-p[-1] / INCH,
        eigen_residual=err,
        seconds=perf_counter() - start,
    )


if __name__ == "__main__":
    for side in SIDES:
        for n, levels in ((24, 0), (48, 0), (72, 0), (48, 1)):
            try:
                m = local_model(side, n, levels)
                first = local_solve(m)
                warm = local_solve(m)
                emit(side=side, n=n, levels=levels, first_s=first["seconds"], **warm)
            except (ArithmeticError, RuntimeError, ValueError) as exc:
                emit(side=side, n=n, levels=levels, status="unresolved", diagnostic=str(exc))
