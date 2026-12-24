"""Self-contained inspection of sampled shell fields and relative mode shapes."""

from __future__ import annotations

import base64
import json
from importlib.resources import files
from pathlib import Path
from typing import TYPE_CHECKING, Literal

import numpy as np

if TYPE_CHECKING:
    from tensyl.shells._coupled_path import CoupledBuckling
    from tensyl.shells.coupled import HarmonicSolution
    from tensyl.shells.solution import Solution
    from tensyl.shells.stability import BucklingResult


def _pack(a):
    """Preserve all stored double precision samples including the two sides of a node."""
    values = np.asarray(a, dtype="<f8")
    if not np.isfinite(values).all():
        raise ValueError("Inspect nonfinite values in the solution before exporting fields.")
    return base64.b64encode(values.tobytes()).decode("ascii")


def _field(view, label, group, key, unit, *, feature=None):
    code = key if feature is None else json.dumps([key, *feature])
    view["fields"].setdefault(code, dict(key=key, label=label, group=group, unit=unit))
    return code


def _solution(view, state, count, angles):
    from tensyl.shells.sampling import base_model
    from tensyl.shells.strength import _metrics

    base = base_model(state)
    view.update(
        kind="field",
        case=state.case,
        geometry=state.geometry,
        residual=state.residual,
        equilibrium_positive=state.positive_definite,
        repeats=getattr(state.model, "repeats", 1),
        orders=getattr(state.model, "orders", (0,)),
        resolution=state.resolution(samples_per_element=count, angles=angles),
        samples=count,
    )
    for name in base.assembly.parts:
        s = state.sample(name, samples_per_element=count, angles=angles)
        x = s.x[..., 0].ravel()
        view["angles"] = s.theta.shape[-1]
        values = {}
        missing = []
        part = dict(
            name=name,
            x=x,
            r=s.radius[..., 0].ravel(),
            u=s.u[..., 0].ravel(),
            values=values,
            missing=missing,
        )
        view["parts"].append(part)
        for k, key in enumerate(("axial", "radial", "circumferential")):
            _field(view, key.capitalize(), "Translation", key, "displacement")
            values[key] = _pack(s.displacement[..., k])
        for k, component in enumerate(("11", "22", "12")):
            for label, field, unit in (
                ("Strain", s.strain, "strain"),
                ("Curvature", s.curvature, "curvature"),
            ):
                key = label.lower() + component
                text = {
                    ("Strain", "12"): "Engineering shear",
                    ("Curvature", "12"): "Engineering twist",
                }.get((label, component), label + " " + component)
                _field(view, text, "Kinematics", key, unit)
                values[key] = _pack(field[..., k])
        for (feature, index, label, fiber, _, _, key), field in _metrics(s, "wall", missing):
            if feature == "section":
                code = _field(view, key, "Section", key, "line" if key[0] == "N" else "moment")
            else:
                unit = {"axial_force": "force", "torque": "couple", "bending_moment": "couple"}.get(
                    key, "stress"
                )
                group = "Ply" if feature == "layer" else "Member"
                title = f"{group} {index + 1}" + (f" · {label}" if label else "")
                measure = {
                    "sigma11": "σ₁₁",
                    "sigma22": "σ₂₂",
                    "tau12": "τ₁₂",
                    "von_mises": "von Mises",
                }.get(key, key.replace("_", " "))
                code = _field(
                    view,
                    f"{title} / {fiber} / {measure}",
                    group,
                    key,
                    unit,
                    feature=(feature, index, label, fiber),
                )
            values[code] = _pack(field)


def _mode(view, result, mode):
    from tensyl.shells.sampling import base_model

    assembly = base_model(result.lower_state).assembly
    coupled = hasattr(mode, "coefficients")
    if coupled:
        orders = mode.orders
        coefficients = mode.coefficients
        order = mode.dominant_order
    else:
        order = mode.order
        orders = (0, order) if order else (0,)
        shape = mode.shape
        coefficients = (
            np.stack((np.zeros_like(shape.real), shape.real, -shape.imag), axis=-1)
            if order
            else shape.real[..., None]
        )
    view.update(
        kind="mode",
        coupled=coupled,
        case=result.increment,
        preload=result.preload,
        search=result.status,
        lower=result.lower,
        upper=result.upper,
        factor=result.factor,
        order=order,
        orders=orders,
        trial=mode.orders if coupled else result.orders,
        equilibrium_residual=getattr(mode, "equilibrium_residual", None),
        residual=mode.residual,
        resolution=mode.resolution(),
        repeats=1,
        samples=0,
        angles=max(96, 16 * max(orders)),
    )
    for key in ("radial", "axial", "circumferential", "magnitude"):
        _field(view, key.capitalize(), "Relative motion", key, "relative")
    start = 0
    for name, shell in assembly.parts.items():
        points = assembly.at(name, u=shell.stations)
        stop = start + shell.elements
        view["parts"].append(
            dict(
                name=name,
                u=shell.stations,
                x=points.x,
                r=points.radius,
                coefficients=_pack(coefficients[start : stop + 1]),
                missing=[],
            )
        )
        start = stop


def _views(name, result, samples=4, angles=None):
    from tensyl.shells._coupled_path import CoupledBuckling
    from tensyl.shells.sampling import FieldQueries
    from tensyl.shells.stability import BucklingResult

    def blank():
        return dict(name=name, fields={}, parts=[])

    if isinstance(result, FieldQueries):
        view = blank()
        _solution(view, result, samples, angles)
        return [view]
    if not isinstance(result, (BucklingResult, CoupledBuckling)):
        raise TypeError("Supply shell solutions or buckling searches.")
    modes = (
        result.modes
        if isinstance(result, BucklingResult)
        else (result.upper_check,)
        if result.upper_check is not None
        else ()
    )
    if not modes:
        view = blank()
        _solution(view, result.lower_state, samples, angles)
        view.update(search=result.status, lower=result.lower)
        return [view]
    out = []
    for mode in modes:
        view = blank()
        _mode(view, result, mode)
        out.append(view)
    return out


def _save(path, title, units, views, report):
    from tensyl.study.runner import _plain

    path = Path(path)
    if path.suffix.lower() not in (".html", ".htm"):
        raise ValueError("Choose an .html file to keep the model and report distinct.")
    if units not in ("SI", "in-lbf"):
        raise ValueError("Choose units='SI' or 'in-lbf'.")
    if not isinstance(title, str) or not title.strip():
        raise ValueError("Give the inspection a nonempty title.")
    data = dict(title=title, units=units, views=_plain(views), report=report)
    payload = json.dumps(data, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    assets = files("tensyl").joinpath("inspector")

    def read(name):
        return assets.joinpath(name).read_text(encoding="utf-8")

    page = (
        read("index.html")
        .replace("/*style*/", read("style.css"))
        .replace("/*plot*/", read("projection.js"))
        .replace("/*viewer*/", read("viewer.js"))
        .replace("/*data*/", payload)
    )
    path.write_text(page, encoding="utf-8")
    return path


def _study(path, run):
    views = []
    for key, result in run.objects.items():
        job = run.bound.study.jobs[key]
        if job.kind == "solve":
            views += _views(key, result, job.samples_per_element, job.angles)
        elif job.kind == "buckling":
            views += _views(key, result)
    return _save(path, run.report["id"], run.report["units"], views, run.report)


def write_html(
    path: str | Path,
    *results: Solution | HarmonicSolution | BucklingResult | CoupledBuckling,
    units: Literal["SI", "in-lbf"],
    title: str = "Shell analysis",
    samples_per_element: int = 4,
    angles: int | None = None,
) -> Path:
    """Export a standalone inspector for solved cases or buckling searches.

    Supply the unit system used in the solves. Inputs use m, N, kg or in,
    lbf, lbm. Only display values change scale. The readout snaps to
    computed samples including one-sided limits at meridional nodes.
    The mode drawing uses relative displacements. No physical mode amplitude
    or local failure load is inferred. For a study, Run.write_html also
    carries the input and its full JSON report.
    """
    if not results:
        raise ValueError("Include at least one solved case or buckling search.")
    views = []
    for result in results:
        case = getattr(result, "case", getattr(result, "increment", None))
        views += _views(getattr(case, "name", ""), result, samples_per_element, angles)
    return _save(path, title, units, views, None)
