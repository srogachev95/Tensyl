"""Command line for local studies. No server, plugin, or project directory required."""

from __future__ import annotations

import argparse
import json
import platform
import sys
from collections.abc import Sequence
from contextlib import nullcontext
from importlib import metadata
from pathlib import Path

import yaml
from pydantic import ValidationError

from tensyl import __version__
from tensyl.study import Drawing, Study, example, parse, prepare, read, run, validate
from tensyl.study._examples import EXAMPLES
from tensyl.study.runner import FORMAT


def _parser():
    parser = argparse.ArgumentParser(
        prog="tensyl",
        description="Inspect a smeared wall, solve a Fourier shell, or compare designs.",
    )
    parser.add_argument("--version", action="version", version=f"Tensyl {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    ex = sub.add_parser("example", help="print an editable study")
    ex.add_argument("name", nargs="?", choices=EXAMPLES, default="tank")
    ex.add_argument("--json", action="store_true", help="print normalized JSON")
    select = sub.add_parser("select", help="print one sweep candidate as a standalone study")
    select.add_argument("file", help="local input path or - for stdin")
    select.add_argument("--sweep", required=True, help="sweep job name")
    select.add_argument("--candidate", type=int, required=True, help="global candidate ID")
    select.add_argument("--json", action="store_true", help="print normalized JSON")
    schema = sub.add_parser("schema", help="print the study JSON Schema")
    schema.add_argument("--version", choices=("v1", "v2"), default="v1")
    sub.add_parser("doctor", help="check the local installation")
    for name, explanation in [
        ("validate", "prepare the drawing and check references"),
        ("run", "solve one YAML or JSON study"),
        ("batch", "run one independent JSON study per line"),
    ]:
        p = sub.add_parser(name, help=explanation)
        p.add_argument("file", nargs="?", default="-", help="local input path or - for stdin")
        if name == "run":
            p.add_argument("--html", type=Path, help="also write a standalone inspection file")
        if name != "batch":
            p.add_argument(
                "--format",
                choices=("text", "json"),
                default="text" if sys.stdout.isatty() else "json",
                help="terminal default is text, redirected default is JSON",
            )
        if name != "validate":
            p.add_argument(
                "--job", dest="jobs", action="append", help="run only this job (repeatable)"
            )
    return parser


def _doctor():
    versions = {}
    for package in ("numpy", "pyyaml", "pydantic", "scipy", "numba", "polars"):
        try:
            versions[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            versions[package] = None
    return dict(
        tensyl=__version__,
        python=platform.python_version(),
        packages=versions,
        solver=all(versions.values()),
        install="uv sync --extra solver",
    )


def _error(exc, name=None):
    detail = dict(type=type(exc).__name__, message=str(exc))
    if isinstance(exc, ValidationError):
        detail["fields"] = [
            {"path": list(e["loc"]), "reason": e["msg"], "type": e["type"]}
            for e in exc.errors(include_url=False, include_input=False, include_context=False)
        ]
    return dict(format=FORMAT, id=name, status="error", error=detail)


_ERRORS = (
    ValueError,
    TypeError,
    KeyError,
    ArithmeticError,
    OSError,
    ImportError,
    RuntimeError,
    yaml.YAMLError,
)


def _batch(args):
    code = 0
    with (
        nullcontext(sys.stdin) if args.file == "-" else Path(args.file).open(encoding="utf-8")
    ) as lines:
        for number, line in enumerate(lines, 1):
            if not line.strip():
                continue
            name = None
            try:
                spec = parse(line, syntax="json")
                name = spec.id
                data = run(spec, jobs=args.jobs).report
            except _ERRORS as exc:
                data = _error(exc, name)
            data["line"] = number
            print(json.dumps(data, allow_nan=False, ensure_ascii=False), flush=True)
            if data["status"] != "computed":
                code = 1
    return code


def _dominant(order, label="Dominant order"):
    return "Edge-only mode" if order is None else f"{label} {order}"


def _loss_mode(loss):
    modes = loss["modes"]
    if not modes:
        return "No mode"
    if len(modes) > 1:
        return f"{len(modes)} modes"
    if "dominant_order" in modes[0]:
        return _dominant(modes[0]["dominant_order"], "order")
    return f"order {loss['order']}"


def _summary(data):
    if "error" in data:
        return data["error"]["message"]
    lines = [f"{data['id']}    {data['units']}    {data['status']}"]
    if data.get("format") == "tensyl.result/v2":
        lines.append(f"{data['cells']} surface cells")
        for name, row in data["jobs"].items():
            lines.append(f"{name}    {row['status']}    {len(row.get('history', []))} samples")
            if row.get("reason"):
                lines.append(row["reason"])
            for event in row.get("events", []):
                lines.append(str(event))
        return "\n".join(lines)
    a = data.get("assembly")
    if a:
        mass = a["mass"]
        unit = "kg" if data["units"] == "SI" else "lbm"
        if mass is not None:
            lines.append(f"  Mass {mass:.7g} {unit}")
        lines.append(f"  {a['axisymmetric_free_dofs']} free coordinates at order zero")
    else:
        for name, section in data["sections"].items():
            lines.append(f"  {name}    {section['model']}    {section['reference']}")
            for row in section["abd"]:
                lines.append("  " + "".join(f"{v:14.6g}" for v in row))
    for name, job in data["jobs"].items():
        lines.append(f"\n{name}    {job['kind']}    {job['status']}")
        if "outcome" in job:
            lines.append(f"  {job['method']}    {job['outcome']}    {job['diagnostic']}")
            for field in ("critical", "prediction", "bracket", "bound", "findings"):
                if job[field] is not None and job[field] != []:
                    lines.append(f"  {field}    {job[field]}")
        report = job.get("convergence")
        if report and report.get("history"):
            for reading in report["history"][-1].get("outputs", []):
                detail = (
                    ""
                    if reading["quality"] == "settled"
                    else (f"    {reading['reason']}    {reading['action']}")
                )
                lines.append(f"  {reading['name']}    {reading['quality']}{detail}")
        if "residual" in job:
            lines.append(f"  Relative residual {job['residual']:.3g}")
        for probe, value in job.get("probes", {}).items():
            lines.append(
                f"  {probe} = {value:.8g}" if value is not None else f"  {probe} unavailable"
            )
        for row in job.get("pickup", []):
            lines.append(f"  {row['part']}    u {row['u']:.6g}    N11 pickup {row['pickup']}")
        if "equilibrium_check" in job:
            extra = job["equilibrium_check"]
            lines.append(f"  Check orders residual {extra['residual']:.3g}")
            if not extra["resolved"]:
                lines.append(
                    f"  Unresolved equilibrium beyond retained orders "
                    f"(limit {extra['tolerance']:.3g}). Refine before sizing."
                )
        if "linear_buckling" in job:
            c = job["linear_buckling"]
            lines.append(
                f"  Frozen {c['status']}    factor {c['factor']}    "
                f"{_dominant(c['dominant_order'], 'dominant order')}    "
                f"{c['quality']}    {c['action']}"
            )
        if "termination" in job:
            lines.append(f"  Path {job['termination']}    {len(job.get('points', []))} equilibria")
            for turn in job.get("turns", []):
                lines.append(f"  Turn at factor {turn['factor']:.8g}")
        if "loss" in job:
            c = job["loss"]
            lines.append(f"  First loss {c['status']}    factor {c['factor']}    {_loss_mode(c)}")
        if "stability" in job:
            c = job["stability"]
            if "nonpositive" in c:
                lines.append(f"  Nonpositive orders {c['nonpositive']}")
            else:
                lines.append(
                    f"  Work ratio {c['ratio']:.6g}    "
                    f"Trial space residual {c['equilibrium_residual']:.3g}"
                    + ("" if c["equilibrium_resolved"] else "    unresolved equilibrium")
                )
            for row in c.get("families", []):
                lines.append(
                    f"  Family {row['family']}    {_dominant(row['dominant_order'], 'order')}    "
                    f"work ratio {row['ratio']:.6g}" + ("    governing" if row["governing"] else "")
                )
        if "search" in job:
            lines.append(f"  {job['search']}    lower {job['lower']}    upper {job['upper']}")
            if job.get("factor") is not None:
                lines.append(f"  Factor {job['factor']:.8g}")
            if "upper_check" in job:
                lines.append(f"  {_dominant(job['upper_check']['dominant_order'])}")
            for mode in job.get("modes", []):
                lines.append(f"  Order {mode['order']}    residual {mode['residual']:.3g}")
            if "competition_limit" in job:
                lines.append(
                    f"  Competing orders checked through factor {job['competition_limit']:.8g}"
                )
                for trial in job["competitors"]:
                    for m in trial["modes"]:
                        lines.append(
                            f"  Competing order {m['order']}    factor {trial['factor']:.8g}"
                        )
        if "rows" in job:
            lines.append(
                f"  {job['converged']}/{len(job['rows'])} converged, {job['invalid']} invalid rows"
            )
        for entry in [
            job,
            *job.get("modes", []),
            *(m for c in job.get("competitors", []) for m in c["modes"]),
            job.get("upper_check", {}),
            job.get("stability", {}),
            job.get("linear_buckling", {}),
            *job.get("loss", {}).get("modes", []),
        ]:
            for r in entry.get("resolution", []):
                if r["findings"]:
                    lines.append(f"  Review {r['part']}    {', '.join(r['findings'])}")
        if "error" in job:
            lines.append(f"  {job['error']['message']}")
    lines.append("\nInspect the JSON evidence before using a result.")
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
    """Return a process exit code and keep result records separate from diagnostics."""
    args = _parser().parse_args(argv)
    name = None
    try:
        if args.command == "example":
            text = example(args.name)
            print(parse(text).model_dump_json(indent=2) if args.json else text.rstrip())
            return 0
        if args.command == "schema":
            definition = Drawing if args.version == "v2" else Study
            print(json.dumps(definition.model_json_schema(), indent=2))
            return 0
        if args.command == "doctor":
            print(json.dumps(_doctor(), indent=2))
            return 0
        if args.command == "batch":
            return _batch(args)
        if args.file == "-":
            raw = sys.stdin.read()
            spec = parse(raw, syntax="json" if raw.lstrip().startswith("{") else "yaml")
        else:
            spec = read(args.file)
        name = spec.id
        if args.command == "select":
            if isinstance(spec, Drawing):
                raise ValueError("Sweep selection is available on v1 studies.")
            try:
                chosen = prepare(spec).candidate(args.sweep, args.candidate)
            except IndexError as exc:
                raise ValueError(str(exc)) from exc
            print(chosen.model_dump_json(indent=2) if args.json else chosen.yaml().rstrip())
            return 0
        if args.command == "validate":
            result = validate(spec)
        else:
            analysis = run(spec, jobs=args.jobs)
            if args.html:
                analysis.write_html(args.html)
            result = analysis.report
    except _ERRORS as exc:
        result = _error(exc, name)
    if args.command == "select":
        print(json.dumps(result, ensure_ascii=False), file=sys.stderr)
        return 1
    if getattr(args, "format", "json") == "text":
        print(_summary(result))
    else:
        print(json.dumps(result, allow_nan=False, ensure_ascii=False))
    return 0 if result["status"] in ("computed", "validated") else 1
