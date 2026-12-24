"""Refine load, mesh and order separately. Print each status including negatives."""

from time import perf_counter

import tensyl as ts
from tensyl import study
from tensyl.study.stage import _hardware


def report(name, model, test, steps, maximum, **options):
    t = perf_counter()
    result = model.capability(test, orders=range(maximum + 1), steps=steps, **options)
    print(
        name,
        len(model._mesh.indices),
        steps,
        maximum,
        result.status,
        result.bracket,
        result.bound,
        [m.orders for m in result.modes],
        result.findings,
        result.diagnostic,
        round(perf_counter() - t, 2),
        flush=True,
    )


def main():
    drawing = study.parse(study.example("stage"))
    prepared = study.prepare(drawing)
    for name in ("isolated", "barrel", "installed", "loaded"):
        j = drawing.jobs[name]
        base, case, loads, test = _hardware(prepared, j, solve=True)
        for mesh, steps, n in ((1, 8, 18), (1, 16, 18), (2, 16, 18), (2, 16, 28), (4, 16, 28)):
            report(
                name,
                base if mesh == 1 else base.refine(mesh),
                test,
                steps,
                n,
                preload=case,
                preload_loads=loads,
            )
    section = ts.prepare(ts.Skin(thickness=0.002, material=ts.IsotropicMaterial(70e9, 0.3)))
    cap = ts.Shell(surface=ts.SphericalCap(1.0, 0.16), section=section, elements=16)
    base = ts.Assembly({"cap": cap}, rings={}).prepare(supports={"cap.end": ts.Edge.clamped()})
    test = ts.DeltaPressure(
        target="cap", through=-4e5, ends={"cap.end": "wall_only"}, reaction="cap.end"
    )
    for mesh, steps, n in ((1, 8, 6), (1, 16, 6), (2, 16, 6), (2, 16, 12), (4, 16, 12)):
        report("cap", base.refine(mesh), test, steps, n)


if __name__ == "__main__":
    main()
