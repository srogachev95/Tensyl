"""Apply a versioned study to the public solver and retain replayable answers."""

from __future__ import annotations

import contextlib
import hashlib
import json
import math
import subprocess
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, fields, is_dataclass
from pathlib import Path
from typing import Any

import numpy as np

from tensyl import __version__
from tensyl.shells.analysis._sizing import label
from tensyl.shells.analysis.capability import search_reading
from tensyl.shells.results.probe import readings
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


def _source():
    """Identify the executed Python source tree even outside a Git checkout."""
    root = Path(__file__).resolve().parents[3]
    revision = None
    if (root / ".git").exists():
        with contextlib.suppress(OSError, subprocess.CalledProcessError):
            revision = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip()
    package = Path(__file__).resolve().parents[1]
    digest = hashlib.sha256()
    for f in sorted(package.rglob("*.py")):
        digest.update(f.relative_to(package).as_posix().encode())
        digest.update(f.read_bytes())
    return dict(revision=revision, source_sha256=digest.hexdigest())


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
    if bound.study.stage is not None:
        from tensyl.study.stage import describe

        data["assembly"] = {**describe(bound), **_source()}
        return _plain(data)
    if bound.base is not None:
        assembly = bound.base.assembly
        data["assembly"] = dict(
            **_source(),
            mass=bound.model.mass if bound.coupled else assembly.mass,
            **_values(
                assembly, "area", "volume", "pressure_volume", "pressure_offset", "length", "closed"
            ),
            axisymmetric_free_dofs=bound.base.free_dofs,
            equilibrium_orders=getattr(bound.model, "orders", (0,)),
            angles=getattr(bound.model, "angles", 1),
            parts={
                key: dict(
                    **_values(part, "elements", "area", "length"),
                    mass=part.mass,
                    land_area=sum(b.area(part) for b in part.regions),
                )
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
    if check._space is not None:
        data["basis"] = check._space.record()
        data["edge_fraction"] = check.edge_fraction
    data["resolution"] = check.resolution()
    if shape:
        data["shape"] = check.coefficients
    return data


def _mode(mode, shape):
    if hasattr(mode, "coefficients"):
        return _coupled(mode, shape=shape)
    item = _values(
        mode, "order", "residual", "eigenvalue", "lower_work", "upper_work", "element_work"
    )
    item["resolution"] = mode.resolution()
    if shape:
        item["shape"] = dict(real=mode.shape.real, imaginary=mode.shape.imag)
    return item


def _solution(bound, job, objects, checks, key, data):
    controls = dict(geometry=job.geometry, steps=job.steps, tolerance=job.tolerance)
    controls["loads"] = bound.loads[job.case]
    if not bound.coupled:
        controls["accuracy"] = job.controls
        controls["probes"] = bound.probes
        controls["absolute"] = job.absolute
    if bound.coupled:
        controls["solver"] = job.solver
    solution = bound.model.solve(bound.cases[job.case], **controls)
    objects[key] = solution
    report = getattr(solution, "convergence", None)
    if hasattr(solution.model, "space"):
        data["basis"] = solution.model.space.record()
    data.update(equilibrium_orders=getattr(solution.model, "orders", (0,)), convergence=report)
    if report and not report.complete:
        data["status"] = "partial"
    data.update(_values(solution, "geometry", "iterations", "residual", "correction", "reactions"))
    values, locations = readings(bound.probes, solution)
    data.update(
        case=job.case,
        equilibrium_positive=solution.positive_definite,
        solver=job.solver,
        products=getattr(solution, "products", 0),
        volume_change=solution.volume_change()
        if solution.case.caps or bound.base.assembly.closed
        else None,
        support_reactions=[
            dict(joint=[loc.left, loc.right], **reaction._asdict())
            for loc, reaction in solution.support_reactions.items()
        ],
        probes=values,
        peak_locations=locations,
    )
    if solution.case.pressure_gradient:
        volume = bound.base.assembly.pressure_volume
        if solution.geometry == "nonlinear":
            volume += data["volume_change"]
        data.update(
            first_moment_change=solution.first_moment_change(),
            pressure_force=solution.case.pressure_gradient * volume,
        )
    args = dict(samples_per_element=job.samples_per_element, angles=job.angles)
    data["joints"] = solution.joints(angles=job.angles).to_dicts()
    data["resolution"] = solution.resolution(**args)
    if job.strength:
        data["strength"] = solution.strength(**args).to_dicts()
    if job.pickup:
        data["pickup"] = [
            row
            for part, locations in job.pickup.items()
            for row in solution.pickup(part, u=locations).to_dicts()
        ]
    if job.check_orders is not None:
        extra = orders(job.check_orders)
        spectrum = solution.equilibrium_spectrum(orders=extra)
        residual = spectrum["residual"].max()
        data["equilibrium_check"] = dict(
            orders=extra,
            residual=residual,
            spectrum=spectrum.to_dicts(),
            tolerance=job.equilibrium_tolerance,
            resolved=residual <= job.equilibrium_tolerance,
        )
    if job.linear_buckling is not None:
        frozen = solution.linear_buckling(
            orders=orders(job.linear_buckling), equilibrium_tolerance=job.equilibrium_tolerance
        )
        checks[key] = frozen
        data["linear_buckling"] = dict(
            **_values(
                frozen,
                "orders",
                "angles",
                "reciprocal",
                "sign_resolved",
                "residual",
                "equilibrium_residual",
                "equilibrium_tolerance",
                "products",
                "energy_fractions",
                "status",
                "factor",
                "dominant_order",
            ),
            resolution=frozen.resolution(),
            **label(frozen.reciprocal, "fixed_prestress"),
        )
        if frozen._space and frozen._space.knots:
            data["linear_buckling"].update(
                basis=frozen._space.record(), edge_fraction=frozen.edge_fraction
            )
    if job.cyclic:
        spectrum = solution.cyclic_stability(orders=orders(job.stability))
        checks[key] = spectrum
        data["stability"] = dict(
            _coupled(spectrum.governing),
            trial_orders=spectrum.orders,
            sector_angles=spectrum.angles,
            family=spectrum.family,
            families=spectrum.table().to_dicts(),
        )
    elif job.stability is not None:
        check = solution.stability(orders=orders(job.stability))
        data["stability"] = (
            _coupled(check)
            if hasattr(solution.model, "base")
            else (_values(check, "orders", "nonpositive", "positive_definite"))
        )
    if job.stability is not None and hasattr(solution.model, "base"):
        evidence = data["stability"]
        evidence["equilibrium_tolerance"] = job.equilibrium_tolerance
        evidence["equilibrium_resolved"] = (
            evidence["equilibrium_residual"] <= job.equilibrium_tolerance
        )
    if job.wrt:
        data["derivatives"] = (
            solution.linearize({**bound.probes, **locations}, wrt=job.wrt).table().to_dicts()
        )


def _axisymmetric_bracket(result, shape):
    return dict(
        order=result.order,
        unresolved_bracket=result.unresolved_bracket,
        modes=[_mode(mode, shape) for mode in result.modes],
        samples=[
            dict(factor=factor, nonpositive=failed, solve_residual=residual)
            for (factor, failed), residual in zip(
                result.samples, result.solve_residuals, strict=True
            )
        ],
    )


def _buckling(bound, job, objects, checks, key, data):
    controls = dict(
        orders=orders(job.orders),
        preload=bound.cases.get(job.preload),
        max_factor=job.max_factor,
        required_factor=None if (job.wrt or job.relative_gap) else job.required_factor,
        intervals=job.intervals,
        rtol=job.rtol,
        tolerance=job.tolerance,
    )
    if bound.coupled:
        controls.update(
            solver=job.solver,
            cyclic=job.cyclic,
            loads=bound.loads[job.increment],
            preload_loads=bound.loads.get(job.preload, ()),
            equilibrium_tolerance=job.equilibrium_tolerance,
            angles=job.angles,
        )
    else:
        controls.update(
            loads=bound.loads[job.increment], preload_loads=bound.loads.get(job.preload, ())
        )
    controls["accuracy"] = job.controls
    result = bound.model.buckling(bound.cases[job.increment], **controls)
    if result.convergence and not result.convergence.resolved:
        data["status"] = "partial"
    objects[key] = result
    data.update(
        _values(result, "lower", "upper", "factor", "rejected", "max_residual", "tolerance")
    )
    data.update(
        solver=job.solver,
        search=result.status,
        orders=result.orders,
        convergence=result.convergence,
        **search_reading(result.convergence),
        required_factor=result.required_factor,
        requirement=result.requirement,
        bound=result.bound,
        increment=job.increment,
        preload=job.preload,
    )
    if hasattr(result, "lower_check"):
        data.update(
            samples=result.samples,
            lower_work=result.lower_work,
            lower_check=_coupled(result.lower_check),
            equilibrium_tolerance=result.equilibrium_tolerance,
        )
        if result.upper_check is not None:
            data["upper_check"] = _coupled(result.upper_check, shape=job.mode_shapes)
    else:
        data.update(_axisymmetric_bracket(result, job.mode_shapes))
    if job.mode_shapes and result.upper_state is not None:
        data["nodes"] = bound.base._mesh.nodes[:, :2]
    if job.relative_gap is not None and result.upper is not None:
        others = result.competitors(
            relative_gap=job.relative_gap, intervals=job.intervals, rtol=job.rtol
        )
        checks[key] = others
        data["competition_limit"] = result.upper * (1 + job.relative_gap)
        data["competitors"] = [
            {
                **_values(entry, "lower", "upper", "orders", "factor", "max_residual", "rejected"),
                **_axisymmetric_bracket(entry, job.mode_shapes),
            }
            for entry in others
        ]
    if job.wrt:
        data["derivatives"] = result.linearize(wrt=job.wrt).table().to_dicts()


def _trace(bound, job, objects, checks, key, data):
    controls = _values(
        job,
        "step",
        "steps",
        "min_step",
        "displacement_scale",
        "tolerance",
        "max_iterations",
        "stop_after_turns",
    )
    controls.update(
        loads=bound.loads[job.increment], preload_loads=bound.loads.get(job.preload, ())
    )
    if not bound.coupled:
        controls["accuracy"] = job.controls
    path = bound.model.trace(
        bound.cases[job.increment], preload=bound.cases.get(job.preload), **controls
    )
    objects[key] = path
    data["convergence"] = path.convergence
    if path.convergence and not path.convergence.resolved:
        data["status"] = "partial"
    data.update(
        increment=job.increment,
        preload=job.preload,
        termination=path.status,
        **_values(path, "displacement_scale", "tolerance", "rejected"),
    )
    if path.status == "step_too_small":
        data["status"] = "partial"
    data["points"] = path.table(bound.probes).to_dicts()
    data["turns"] = []
    for turn in path.turns:
        state = turn.solution()
        values, locations = readings(bound.probes, state)
        data["turns"].append(dict(**_plain(turn), probes=values, peak_locations=locations))
    if job.orders is not None:
        loss = path.buckling(
            cyclic=job.cyclic,
            orders=orders(job.orders),
            angles=job.angles,
            rtol=job.rtol,
            equilibrium_tolerance=job.equilibrium_tolerance,
        )
        checks[key] = loss
        data["loss"] = dict(
            **_values(
                loss,
                "orders",
                "before",
                "after",
                "turn",
                "work",
                "samples",
                "equilibrium_tolerance",
                "status",
                "factor",
                "order",
            ),
            modes=[_mode(mode, job.mode_shapes) for mode in loss.modes],
        )
        if job.mode_shapes and loss.modes:
            data["loss"]["nodes"] = bound.base._mesh.nodes[:, :2]


def _sweep(bound, job, objects, checks, key, data):
    sweep = bound.sweeps[key]
    table = sweep.solve(
        [bound.cases[name] for name in job.cases],
        probes=bound.probes,
        orders=orders(job.stability),
        candidates=job.candidates,
        loads={k: bound.loads[k] for k in job.cases if bound.loads[k]},
        accuracy=job.controls,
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
    checks: dict[str, Any]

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
    checks: dict[str, Any] = {}
    execute = {"solve": _solution, "buckling": _buckling, "sweep": _sweep, "trace": _trace}
    if bound.study.stage is not None:
        from tensyl.study.stage import execute as stage_job

        execute.update(service=stage_job, capability=stage_job)
    for key in selected:
        job = choices[key]
        data = {"kind": job.kind, "status": "computed"}
        try:
            execute[job.kind](bound, job, objects, checks, key, data)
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
    return Run(bound, objects, report, checks)
