"""Replay both example assemblies after changing one physical assumption at a time."""

from __future__ import annotations

import json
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
    for variant in ("continuous", "elastic"):
        d = study.parse(study.example("interstage")).model_dump()
        if variant == "elastic":
            d["rings"]["mount"]["attachments"]["skirt.end"] = {
                "flexible": dict(kind="elastic", stiffness=[1e9, 1e9, 1e9, 1e6])
            }
        run(variant, d, "biased")
    for variant in ("fixed_pitch", "fixed_count"):
        d = study.parse(study.example("taper")).model_dump()
        if variant == "fixed_pitch":
            ribs = d["walls"]["grid"]["layers"][1]["ribs"]
            stringer = next(rib for rib in ribs if rib["name"] == "stringer")
            stringer.update(count=None, pitch=0.09)
        run(variant, d, "firing")
