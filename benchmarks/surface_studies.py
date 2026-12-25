"""Replay both example assemblies after changing one physical assumption at a time."""

from __future__ import annotations

import json
from math import pi
from time import perf_counter

from tensyl import study


def run(name, data, job):
    start = perf_counter()
    spec = study.parse(data)
    assert study.parse(spec.yaml()) == study.parse(spec.model_dump_json(), syntax="json")
    model = spec.prepare()
    answer = model.solve(job)
    result = answer.report
    summary = dict(
        variant=name,
        status=result["status"],
        cells=len(model.cells),
        area=model.area,
        seconds=perf_counter() - start,
    )
    if answer.checkpoint is None:
        summary["reason"] = result["reason"]
    else:
        final = result["history"][-1]
        summary.update(
            mass=final["mass"],
            maximum_stress=final["strength"]["peak"]["stress"],
            governing=result["governing"],
            reactions=result["reactions"],
            prediction=result.get("prediction"),
            events=result["events"],
        )
        if "skirt.end" in result["connections"]:
            summary["transfer"] = [
                r["force"][0] for r in result["connections"]["skirt.end"]["arcs"]
            ]
    print(json.dumps(summary, allow_nan=False), flush=True)


if __name__ == "__main__":
    for variant in ("continuous", "interrupted", "mixed", "notch", "window", "rounded"):
        d = study.parse(study.example("interstage")).model_dump()
        ring = d["rings"]["mount"]
        if variant == "continuous":
            ring["attachments"] = {}
        if variant == "mixed":
            ring["attachments"]["skirt.end"] = {
                "weld": dict(count=2, span=4 * pi / 9, angle=pi / 4),
                "flexible": dict(
                    count=2,
                    span=4 * pi / 9,
                    angle=3 * pi / 4,
                    kind="elastic",
                    stiffness=[1e9, 1e9, 1e9, 1e6],
                ),
            }
        if variant in ("notch", "window", "rounded"):
            opening = dict(kind="window", start=0.8, end=1.0, count=4, span=pi / 18)
            if variant == "window":
                opening.update(start=0.75, end=0.95)
            if variant == "rounded":
                opening.update(kind="rounded", radius=0.035, divisions=12)
            d["parts"]["skirt"]["openings"] = {"slots": opening}
        run(variant, d, "biased")
    for variant in ("fixed_pitch", "fixed_count"):
        d = study.parse(study.example("taper")).model_dump()
        if variant == "fixed_pitch":
            grid = d["walls"]["grid"]
            grid.pop("stringer_count")
            grid["dimensions"].update(stringer_pitch=0.09, skin_thickness=0.01)
        run(variant, d, "firing")
