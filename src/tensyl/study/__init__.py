"""Versioned study files for the Tensyl drawing and solver APIs."""

from collections.abc import Mapping
from pathlib import Path

from tensyl.study import schema
from tensyl.study._examples import example
from tensyl.study.capture import capture
from tensyl.study.drawing import Drawing
from tensyl.study.model import PreparedStudy
from tensyl.study.model import prepare as _prepare
from tensyl.study.runner import Run
from tensyl.study.runner import run as _run
from tensyl.study.runner import validate as _validate
from tensyl.study.schema import Study


def parse(data, *, syntax="yaml"):
    """Read the format before binding names or interpreting any load."""
    payload = schema._payload(data, syntax)
    if isinstance(payload, Mapping) and payload.get("format") == "tensyl.study/v2":
        return Drawing.model_validate(payload)
    return Study.model_validate(payload)


def read(path):
    """Read a local study file, preserving its format and original drawing."""
    p = Path(path)
    if p.suffix.lower() not in (".json", ".yml", ".yaml"):
        raise ValueError("Use a .json, .yaml or .yml file.")
    return parse(
        p.read_text(encoding="utf-8"), syntax="json" if p.suffix.lower() == ".json" else "yaml"
    )


def prepare(study):
    """Resolve names and geometry on a new, independent preparation."""
    return study.prepare() if isinstance(study, Drawing) else _prepare(study)


def validate(study):
    """Report the resolved drawing without computing mechanical equilibrium."""
    if isinstance(study, (Study, PreparedStudy)):
        return _validate(study)
    return (prepare(study) if isinstance(study, Drawing) else study).validate()


def run(study, *, jobs=None):
    """Execute the requested jobs or named surface histories and retain their results."""
    if isinstance(study, (Study, PreparedStudy)):
        return _run(study, jobs=jobs)
    from tensyl.study.drawing.report import run_drawing

    return run_drawing(prepare(study) if isinstance(study, Drawing) else study, jobs)


__all__ = [
    "capture",
    "example",
    "Study",
    "Drawing",
    "PreparedStudy",
    "parse",
    "read",
    "prepare",
    "Run",
    "run",
    "validate",
]
