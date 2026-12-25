"""Portable surface histories including the drawing, mesh and measured coverage."""

from __future__ import annotations

import html
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from tensyl.study.runner import _plain


def _display(v):
    if v is None:
        return "—"
    if isinstance(v, float):
        return f"{v:.6g}"
    if isinstance(v, dict):
        return " · ".join(f"{n} {html.escape(k)}" for k, n in v.items())
    return html.escape(str(v))


def _map(model, result):
    """Plot only retained integration points. An opening should remain blank."""
    field = model.temperature(result.checkpoint.temperature)
    lo, hi = float(field.values.min()), float(field.values.max())
    yield f"<details><summary>Final surface temperatures · {lo:.5g} to {hi:.5g} K</summary>"
    yield (
        "<p>Each point is an integration station. Angle increases to the right "
        "from 0° to 360°. The part coordinate increases from bottom to top. "
        "Hover for the local temperature and allowable ratio.</p>"
    )
    yield f'<p>{lo:.4g} K <span class="scale"></span> {hi:.4g} K</p>'
    for name in model.profiles:
        yield f"<h3>{html.escape(name)}</h3>"
        yield '<svg viewBox="-5 -5 730 160" role="img" aria-label="Surface temperature">'
        for i in np.flatnonzero(model.owners == name):
            t = field.values[i]
            fraction = (t - lo) / max(hi - lo, 1e-12)
            x = np.degrees(model.angle[i])
            value = result.utilization[i]
            ratio = f"{value:.4g}" if np.isfinite(value) else "unavailable"
            color = f"hsl({210 - 185 * fraction:.1f},72%,45%)"
            yield (
                f'<circle cx="{2 * x:.3f}" cy="{150 * (1 - model.u[i]):.3f}" r="3" fill="{color}">'
                f"<title>{x:.2f}° · u {model.u[i]:.4f} · {t:.3f} K · ratio {ratio}</title></circle>"
            )
        yield "</svg>"
    yield "</details>"


@dataclass(frozen=True)
class DrawingRun:
    bound: Any
    objects: dict
    report: dict

    def json(self, *, indent=None):
        return json.dumps(self.report, indent=indent, allow_nan=False)

    def write_html(self, path):
        target = Path(path)
        body = []
        for name, row in self.report["jobs"].items():
            body.append("<h2>" + html.escape(name) + " · " + row["status"] + "</h2>")
            if row.get("reason"):
                body.append("<p>" + html.escape(row["reason"]) + "</p>")
            for event in row.get("events", []):
                a, b = event["bracket"]
                body.append(
                    f'<p class="warning">{html.escape(event["case"])} · '
                    f"{event['kind']} {event['status']} between {a:.5g} and {b:.5g}</p>"
                )
            if "prediction" in row:
                estimate = row["prediction"]
                body.append(f"<p>Linear buckling factor · {_display(estimate.get('factor'))}</p>")
            body.append(
                "<div><table><tr><th>Case</th><th>Fraction</th><th>Min K</th><th>Max K</th>"
                "<th>Temperature coverage</th><th>Peak MPa</th><th>Largest ratio</th>"
                "<th>Strength coverage</th><th>Work ratio</th></tr>"
            )
            for sample in row.get("history", []):
                th = sample["thermal"]
                strength = sample["strength"]
                values = [
                    sample["case"],
                    sample["fraction"],
                    th["minimum"],
                    th["maximum"],
                    th["coverage"],
                    strength["peak"]["stress"] / 1e6,
                    (strength["governing"] or {}).get("ratio"),
                    strength["coverage"],
                    sample["work_ratio"],
                ]
                cells = "".join("<td>" + _display(v) + "</td>" for v in values)
                body.append("<tr>" + cells + "</tr>")
            body.append("</table></div>")
            warnings = sorted(
                {
                    item
                    for sample in row.get("history", [])
                    for key in ("missing", "unverified_curvature", "findings")
                    for item in sample["strength"][key]
                }
            )
            if warnings:
                body.append("<p>Review " + html.escape(", ".join(warnings)) + "</p>")
            if row["status"] == "computed":
                body.extend(_map(self.bound, self.objects[name]))
        target.write_text(
            "<!doctype html><meta charset=utf-8><meta name=viewport content='width=device-width'>"
            "<title>Tensyl · Surface histories</title>"
            "<style>body{font:15px system-ui;margin:3vw auto;max-width:1100px;"
            "padding:1.5em;color:#18364d}h2{font-size:1.3em;margin-top:2em}"
            "table{border-collapse:collapse;font-variant-numeric:tabular-nums;width:100%}"
            "div,pre{overflow:auto}th{background:#eaf1f5}.warning{color:#943f10}"
            "svg{width:100%;background:#f2f6f8}summary{cursor:pointer;font-weight:600}"
            "details{margin:1.5em 0}.scale{display:inline-block;width:160px;height:10px;"
            "background:linear-gradient(90deg,#2069c5,#12c795,#91c521,#c56420)}"
            "td,th{padding:.65em;border-bottom:1px solid #ccd9df;text-align:right}</style><h1>"
            + html.escape(self.report["id"])
            + "</h1><p>Experimental equivalent shell · SI · Static samples only</p>"
            + "".join(body)
            + "<details><summary>Drawing and sample records</summary><pre>"
            + html.escape(self.json(indent=2))
            + "</pre></details>",
            encoding="utf-8",
        )
        return target


def run_drawing(m, jobs):
    choices = m.study.cases if jobs is None else [jobs] if isinstance(jobs, str) else list(jobs)
    # A missing temperature anchor in one case must not suppress independent roots.
    report = m.validate(check_temperatures=False)
    report["status"] = "computed"
    objects = {}
    solved = {}

    def compute(name):
        if name not in solved:
            parent = m.study.cases[name].parent
            prior = compute(parent).checkpoint if parent else None
            if parent and prior is None:
                raise ArithmeticError(f"Parent {parent} has no accepted checkpoint.")
            solved[name] = m.solve(name, restart=prior)
        return solved[name]

    for name in choices:
        if name not in m.study.cases:
            raise ValueError(f"Unknown case {name}.")
        try:
            result = compute(name)
            objects[name] = result
            row = result.report
        except (ValueError, ArithmeticError) as exc:
            row = dict(status="unresolved", reason=str(exc))
        report["jobs"][name] = row
        if row["status"] != "computed":
            report["status"] = "partial"
    return DrawingRun(m, objects, _plain(report))
