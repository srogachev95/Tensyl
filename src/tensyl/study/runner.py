"""Apply a versioned study to the public solver and retain replayable answers."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, fields, is_dataclass
from pathlib import Path
from typing import Any

import numpy as np

from tensyl import __version__
from tensyl.study import schema as spec
from tensyl.study.model import PreparedStudy, orders, prepare

FORMAT = "tensyl.result/v1"


def _values(value, *names):
    return {name: getattr(value, name) for name in names}


def _plain(value: Any) -> Any:
    """Plain JSON. Unavailable entries in numerical tables become null."""
    if isinstance(value, np.ndarray):
        return _plain(value.tolist())
    if isinstance(value, np.generic):
        return _plain(value.item())
    if isinstance(value, Mapping):
        return {name: _plain(v) for name, v in value.items()}
    if is_dataclass(value) and not isinstance(value, type):
        return {
            f.name: _plain(getattr(value, f.name))
            for f in fields(value)
            if not f.name.startswith("_")
        }
    if isinstance(value, (tuple, list)):
        return [_plain(i) for i in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def _description(bound):
    sections = {
        label: _values(
            section,
            "model",
            "dimensions",
            "abd",
            "As",
            "frame",
            "reference",
            "areal_mass",
            "validity",
            "assumptions",
            "capabilities",
        )
        for label, section in bound.sections.items()
    }
    raw = bound.study.model_dump_json()
    data = dict(
        format=FORMAT,
        id=bound.study.id,
        units=bound.study.units,
        version=__version__,
        input_sha256=hashlib.sha256(raw.encode("utf-8")).hexdigest(),
        input=json.loads(raw),
        sections=sections,
    )
    if bound.base is not None:
        assembly = bound.base.assembly
        data["assembly"] = dict(
            **_values(assembly, "mass", "area", "volume", "length", "closed"),
            axisymmetric_free_dofs=bound.base.free_dofs,
            equilibrium_orders=getattr(bound.model, "orders", (0,)),
            angles=getattr(bound.model, "angles", 1),
            parts={
                key: _values(part, "elements", "mass", "area", "length")
                for key, part in assembly.parts.items()
            },
        )
    return _plain(data)


def validate(study: spec.Study | PreparedStudy) -> dict:
    """Return drawing, input digest, matrices and model size without solving."""
    bound = study if isinstance(study, PreparedStudy) else prepare(study)
    return {**_description(bound), "status": "validated", "jobs": {}}


def _coupled(check, *, shape=False):
    data = _values(
        check,
        "orders",
        "angles",
        "ratio",
        "residual",
        "equilibrium_residual",
        "dominant_order",
        "energy_fractions",
        "products",
    )
    data["resolution"] = check.resolution()
    if shape:
        data["shape"] = check.coefficients
    return data


def _solution(bound, job, objects, key, data):
    controls = dict(geometry=job.geometry, steps=job.steps, tolerance=job.tolerance)
    if bound.coupled:
        controls["loads"] = bound.loads[job.case]
    solution = bound.model.solve(bound.cases[job.case], **controls)
    objects[key] = solution
    data.update(_values(solution, "geometry", "iterations", "residual", "correction", "reactions"))
    data.update(
        case=job.case,
        equilibrium_positive=solution.positive_definite,
        support_reactions=[
            dict(joint=[loc.left, loc.right], **reaction._asdict())
            for loc, reaction in solution.support_reactions.items()
        ],
        probes={name: p(solution) for name, p in bound.probes.items()},
    )
    args = dict(samples_per_element=job.samples_per_element, angles=job.angles)
    data["joints"] = solution.joints(angles=job.angles).to_dicts()
    data["resolution"] = solution.resolution(**args)
    if job.strength:
        data["strength"] = solution.strength(**args).to_dicts()
    if job.stability is not None:
        check = solution.stability(orders=orders(job.stability))
        data["stability"] = (
            _coupled(check)
            if bound.coupled
            else (_values(check, "orders", "nonpositive", "positive_definite"))
        )
    if job.wrt:
        data["derivatives"] = solution.linearize(bound.probes, wrt=job.wrt).table().to_dicts()


def _buckling(bound, job, objects, key, data):
    controls = dict(
        orders=orders(job.orders),
        preload=bound.cases.get(job.preload),
        max_factor=job.max_factor,
        intervals=job.intervals,
        rtol=job.rtol,
        tolerance=job.tolerance,
    )
    if bound.coupled:
        controls.update(
            loads=bound.loads[job.increment],
            preload_loads=bound.loads.get(job.preload, ()),
            equilibrium_tolerance=job.equilibrium_tolerance,
            angles=job.angles,
        )
    result = bound.model.buckling(bound.cases[job.increment], **controls)
    objects[key] = result
    data.update(
        _values(result, "lower", "upper", "factor", "rejected", "max_residual", "tolerance")
    )
    data.update(
        search=result.status,
        orders=controls["orders"],
        increment=job.increment,
        preload=job.preload,
    )
    if bound.coupled:
        data.update(
            samples=result.samples,
            lower_work=result.lower_work,
            lower_check=_coupled(result.lower_check),
            equilibrium_tolerance=result.equilibrium_tolerance,
        )
        if result.upper_check is not None:
            data["upper_check"] = _coupled(result.upper_check, shape=job.mode_shapes)
    else:
        data.update(
            order=result.order,
            modes=[],
            samples=[
                dict(factor=factor, nonpositive=failed, solve_residual=residual)
                for (factor, failed), residual in zip(
                    result.samples, result.solve_residuals, strict=True
                )
            ],
        )
        for mode in result.modes:
            item = _values(
                mode, "order", "residual", "eigenvalue", "lower_work", "upper_work", "element_work"
            )
            item["resolution"] = mode.resolution()
            if job.mode_shapes:
                item["shape"] = dict(real=mode.shape.real, imaginary=mode.shape.imag)
            data["modes"].append(item)
    if job.mode_shapes and result.upper_state is not None:
        data["nodes"] = bound.base._mesh.nodes[:, :2]
    if job.wrt:
        data["derivatives"] = result.linearize(wrt=job.wrt).table().to_dicts()


def _sweep(bound, job, objects, key, data):
    sweep = bound.sweeps[key]
    table = sweep.solve(
        [bound.cases[name] for name in job.cases],
        probes=bound.probes,
        orders=orders(job.stability),
        candidates=job.candidates,
        size=job.size,
        steps=job.steps,
        tolerance=job.tolerance,
    )
    objects[key] = table
    rows = table.to_dicts()
    data.update(
        rows=rows,
        population=len(sweep),
        converged=sum(r["converged"] for r in rows),
        invalid=sum(not r["valid"] for r in rows),
    )
    if any(r["valid"] and (not r["converged"] or r["diagnostic"]) for r in rows):
        data["status"] = "partial"


@dataclass(slots=True)
class Run:
    """An in-memory study result. objects holds solutions, brackets and sweep tables."""

    bound: PreparedStudy
    objects: dict[str, Any]
    report: dict[str, Any]

    def write_html(self, path: str | Path) -> Path:
        """Write the solved fields, mode shapes and study record to one offline file."""
        from tensyl.inspection import _study

        return _study(path, self)

    def json(self, *, indent: int | None = None) -> str:
        """One portable result including the normalized input. Numeric gaps are null."""
        return json.dumps(self.report, indent=indent, ensure_ascii=False, allow_nan=False)


def run(study: spec.Study | PreparedStudy, *, jobs: Iterable[str] | str | None = None) -> Run:
    """Execute selected named jobs, retaining independent successes on failure.

    Invalid input and unknown job names raise before analysis. Inspect status,
    per-job error and numerical checks before reading a value. A completed
    analysis makes no strength, buckling or applicability decision.
    """
    bound = study if isinstance(study, PreparedStudy) else prepare(study)
    choices = bound.study.jobs
    if isinstance(jobs, str):
        jobs = (jobs,)
    selected = list(choices if jobs is None else jobs)
    if (
        not selected
        and jobs is not None
        or len(set(selected)) != len(selected)
        or any(key not in choices for key in selected)
    ):
        raise ValueError(f"Select unique job names from {tuple(choices)}.")
    report = _description(bound)
    objects: dict[str, Any] = {}
    results: dict[str, Any] = {}
    execute = {"solve": _solution, "buckling": _buckling, "sweep": _sweep}
    for key in selected:
        job = choices[key]
        data = {"kind": job.kind, "status": "computed"}
        try:
            execute[job.kind](bound, job, objects, key, data)
        except (
            ValueError,
            TypeError,
            KeyError,
            RuntimeError,
            ArithmeticError,
            ImportError,
            np.linalg.LinAlgError,
        ) as exc:
            data["status"] = "partial" if key in objects else "error"
            data["error"] = {"type": type(exc).__name__, "message": str(exc)}
        results[key] = _plain(data)
    status = "computed"
    if any(r["status"] != "computed" for r in results.values()):
        status = "partial" if objects else "error"
    report.update(status=status, jobs=results)
    return Run(bound, objects, report)
