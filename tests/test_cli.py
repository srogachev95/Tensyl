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
    pytest.importorskip("jax")
    monkeypatch.setattr(sys, "stdin", StringIO(study.example("tank")))
    assert main(["run", "--job", "vacuum", "--format", "text"]) == 0
    text = capsys.readouterr().out
    assert "Order 5" in text and "bracketed" in text and "Review barrel" in text
    assert "service" not in text and "gauges" not in text
