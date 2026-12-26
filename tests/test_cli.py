"""Terminal and machine contracts share one local study runner."""

import json
import subprocess
import sys
from io import StringIO

import pytest

from tensyl import study
from tensyl.study.cli import main


def test_module_example_and_schema(capsys):
    process = subprocess.run(
        [sys.executable, "-m", "tensyl", "example", "section"],
        text=True,
        capture_output=True,
        check=True,
    )
    assert process.stdout == study.example("section")
    assert main(["example", "tank", "--json"]) == 0
    assert study.parse(capsys.readouterr().out, syntax="json") == study.parse(study.example())
    assert main(["schema"]) == 0
    assert json.loads(capsys.readouterr().out) == study.Study.model_json_schema()
    assert main(["doctor"]) == 0
    assert json.loads(capsys.readouterr().out)["packages"]["numpy"]


def test_validate_and_run_diagnostics(tmp_path, capsys, monkeypatch):
    path = tmp_path / "section.yaml"
    path.write_text(study.example("section"))
    assert main(["validate", str(path), "--format", "json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["status"] == "validated"
    assert main(["run", str(path), "--format", "text"]) == 0
    assert "inward" in capsys.readouterr().out
    monkeypatch.setattr(sys, "stdin", StringIO(study.example("section")))
    assert main(["run", "-", "--format", "json"]) == 0
    assert json.loads(capsys.readouterr().out)["input_sha256"] == data["input_sha256"]
    path.write_text(study.example("section").replace("thickness: 0.002", "thickness: -1"))
    assert main(["validate", str(path), "--format", "json"]) == 1
    bad = json.loads(capsys.readouterr().out)
    assert bad["status"] == "error"
    assert "thickness" in bad["error"]["fields"][0]["path"]
    assert main(["run", str(tmp_path / "absent.json"), "--format", "json"]) == 1
    assert json.loads(capsys.readouterr().out)["error"]["type"] == "FileNotFoundError"


def test_batch_resumes_after_corrupt_and_semantically_bad_record(monkeypatch, capsys):
    text = study.parse(study.example("section")).model_dump_json()
    lines = [
        text,
        "{broken",
        "",
        text.replace("inward", "duplicate", 1).replace(
            '"material":"aluminum"', '"material":"steel"'
        ),
        text,
    ]
    monkeypatch.setattr(sys, "stdin", StringIO("\n".join(lines)))
    assert main(["batch"]) == 1
    replies = [json.loads(line) for line in capsys.readouterr().out.splitlines()]
    assert [r["line"] for r in replies] == [1, 2, 4, 5]
    assert [r["status"] for r in replies] == ["computed", "error", "error", "computed"]
    assert replies[0]["input_sha256"] == replies[-1]["input_sha256"]
    assert replies[2]["id"] == "basic-section"


def test_selected_job_human_summary(monkeypatch, capsys):
    pytest.importorskip("numba")
    monkeypatch.setattr(sys, "stdin", StringIO(study.example("tank")))
    assert main(["run", "--job", "vacuum", "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert "Order 5" in text and "bracketed" in text and "Review barrel" in text
    assert "service" not in text and "gauges" not in text


def test_edge_only_summary_distinguishes_the_absent_order_from_zero():
    from tensyl.study.cli import _summary

    family = dict(family=1, dominant_order=None, ratio=-0.2, governing=True)
    check = dict(
        ratio=-0.2,
        equilibrium_residual=0.0,
        equilibrium_resolved=True,
        families=[family, dict(family, family=0, dominant_order=0, governing=False)],
    )
    job = dict(
        kind="check",
        status="computed",
        stability=check,
        search="bracketed",
        lower=0.8,
        upper=1.0,
        upper_check=family,
    )
    s = _summary(dict(id="tube", units="SI", status="computed", sections={}, jobs={"trial": job}))
    assert "Family 0    order 0" in s
    assert s.count("Edge-only mode") == 2
    assert "order None" not in s


@pytest.mark.parametrize(
    ("modes", "order", "label"),
    [
        ([{"dominant_order": None}], None, "Edge-only mode"),
        ([], None, "No mode"),
        ([{"dominant_order": 0}], 0, "order 0"),
        ([{"order": 0}], 0, "order 0"),
        ([{"order": 2}, {"order": 3}], None, "2 modes"),
    ],
)
def test_traced_loss_summary(modes, order, label):
    from tensyl.study.cli import _summary

    status = "bracketed" if modes else "no_loss_sampled"
    loss = dict(status=status, factor=1.0 if modes else None, order=order, modes=modes)
    job = dict(kind="trace", status="computed", loss=loss)
    s = _summary(dict(id="tube", units="SI", status="computed", sections={}, jobs={"trial": job}))
    assert f"First loss {status}    factor {loss['factor']}    {label}" in s
    assert "order None" not in s
