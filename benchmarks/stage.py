"""Run uv run --extra solver python benchmarks/stage.py for stage timings."""

import platform
import resource
from statistics import median
from time import perf_counter

import numpy as np

import tensyl as ts
from tensyl.shells.system._spans import full_solve


def stage(n):
    section = ts.prepare(
        ts.Skin(thickness=0.01, material=ts.IsotropicMaterial(70e9, 0.3, density=2700))
    )

    def part(surface):
        return ts.Shell(surface=surface, section=section, elements=n)

    b = part(ts.Cylinder(1, 2))
    h = part(ts.EllipsoidalHead(radius=1, depth=0.5, end="start"))
    t = part(ts.EllipsoidalHead(radius=1, depth=0.5, end="end"))
    return ts.Assembly(
        {"a": h, "b": b, "d": h, "c": b, "t": t},
        rings={
            "mount": ts.Ring("a.end", "b.start"),
            "middle": ts.Ring("d.end", "b.end", "c.start"),
            "top": ts.Ring("c.end", "t.start"),
        },
        cavities={"aft": ts.Cavity("a", "b", "d"), "front": ts.Cavity("d", "c", "t")},
    ).prepare(supports={"mount": ts.Edge.clamped()})


def measure(fn, repeats=3):
    times = []
    for _ in range(repeats):
        t = perf_counter()
        run = fn()
        times.append(perf_counter() - t)
    return median(times), run


def main():
    case = ts.Case(name="service", cavities={"aft": 1e5, "front": 2e5})
    for n in (8, 16, 32, 64):
        setup, m = measure(lambda n=n: stage(n))
        cold, s = measure(lambda m=m: m.solve(case), 1)
        T, p = m.coordinates.restriction((0,))
        A = (T.T @ s.evaluation.tangent @ T).tocsc()
        f = np.random.default_rng(42).normal(size=A.shape[0])
        direct, x = measure(lambda A=A, f=f: full_solve(A, f), 10)
        schur, y = measure(lambda p=p, A=A, f=f: p.solve(A, f), 10)
        assert np.linalg.norm(x - y) < 1e-8 * np.linalg.norm(x)
        print(
            f"{5 * n} elements setup {setup:.4g} first {cold:.4g} direct {direct:.5g} "
            f"reduced {schur:.5g} positive {p.positive(A)}",
            flush=True,
        )
    m = stage(8)
    probe = ts.Probe("d", "N11", u=0.5)
    for count in (1, 32, 256):
        designs = m.designs(
            {
                "d": ts.SkinSweep(
                    m.assembly.parts["d"].section.wall, thickness=np.linspace(0.007, 0.012, count)
                )
            }
        )
        elapsed, df = measure(lambda designs=designs: designs.solve(case, probes={"head": probe}))
        scalar, values = measure(
            lambda designs=designs, count=count: [
                probe(designs.design(i).solve(case)) for i in range(count)
            ]
        )
        np.testing.assert_allclose(df["head"], values, rtol=1e-9)
        print(
            count,
            "drawings per second",
            round(count / elapsed, 2),
            "individual",
            round(count / scalar, 2),
            flush=True,
        )
    test = ts.DeltaPressure(target="d", through=-50000, reaction="mount")
    cap = m.assembly.isolate("d").prepare(supports={"middle": ts.Edge.clamped()})
    alone = ts.DeltaPressure(
        target="d", through=-9e6, reaction="middle", ends={"middle": "wall_only"}
    )
    for name, model, action, options in [
        ("dome", cap, alone, {}),
        ("estimate", cap, alone, dict(method="linear")),
        ("installed", m, test, {}),
        *(
            (
                control,
                m,
                test,
                dict(
                    preload=ts.Case(
                        name="wet",
                        acceleration=10,
                        fill_control=control,
                        cavities={"aft": ts.Fill(density=900, ullage_pressure=1e5, fraction=0.5)},
                    )
                ),
            )
            for control in ("fixed_mass", "fixed_level")
        ),
    ]:
        elapsed, result = measure(
            lambda model=model, action=action, options=options: model.capability(
                action, orders=range(9), steps=2, **options
            )
        )
        print(name, result.status, round(1 / elapsed, 3), "searches per second", flush=True)
    print(platform.platform(), "ru_maxrss", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    main()
