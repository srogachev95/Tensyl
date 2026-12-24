"""Replay the installed drawing across the Python, YAML, JSON and CLI interfaces."""

import json

import numpy as np
import pytest

from tensyl import study
from tensyl.study.cli import main

pytest.importorskip("jax")


def test_full_stage_round_trip(tmp_path, capsys):
    b = study.prepare(study.parse(study.example("stage")))
    s = study.capture(
        b.model,
        id="vehicle",
        units="SI",
        cases=b.cases.values(),
        loads=b.loads,
        probes=b.probes,
        jobs={k: j.model_dump() for k, j in b.study.jobs.items()},
    )
    run = study.run(study.parse(s.yaml()))
    result = json.loads(run.json())
    assert result["status"] == "computed"
    assert result["assembly"]["faces"]["fuel"]["dome"] == -1
    assert len(result["assembly"]["source_sha256"]) == 64
    jobs = result["jobs"]
    assert jobs["service"]["strength"]
    assert jobs["service"]["liquids"]["fuel"]["mass"] == pytest.approx(800 * 1.5 * np.pi)
    # In this coarse demonstration the first upper trial only loses
    # orders 0 and 1, but order 2 crosses earlier on the connected path.
    entry = jobs["isolated"]
    assert entry["modes"][0]["orders"] == [2]
    assert entry["critical"] == pytest.approx(-2205447, rel=1e-5)
    assert all(row["orders"] == list(range(13)) for row in entry["history"])
    assert jobs["bound"]["bound"] == -50000
    for name in ("installed", "loaded"):
        assert jobs[name]["outcome"] == "static_divergence"
        assert jobs[name]["modes"][0]["orders"] == [2]
        assert jobs[name]["event"]["pressure"]["dome"]["increment"] == jobs[name]["critical"]
    assert jobs["loaded"]["critical"] != jobs["installed"]["critical"]
    assert jobs["barrel"]["critical"] < 0
    assert jobs["supported"]["bound"] == -50000
    path = tmp_path / "stage.json"
    path.write_text(s.model_dump_json())
    assert (
        main(
            [
                "run",
                str(path),
                "--job",
                "service",
                "--format",
                "json",
                "--html",
                str(tmp_path / "study.html"),
            ]
        )
        == 0
    )
    row = json.loads(capsys.readouterr().out)["jobs"]["service"]
    assert row["probes"] == pytest.approx(jobs["service"]["probes"])
    assert (tmp_path / "study.html").is_file()


def test_sleeve_and_invalid_inputs():
    s = study.parse(study.example("sleeve"))
    run = study.run(s)
    assert run.report["status"] == "computed"
    service = run.objects["joints"]
    for k in ("lower", "upper"):
        np.testing.assert_allclose(service.connection(k).balance(), 0.0, atol=1e-4)
    assert s.stage is not None
    s.stage.cavities["tank"].seals = []
    with pytest.raises(ValueError, match="seal"):
        study.prepare(s)
    invalid = study.parse(study.example("stage")).model_dump()
    invalid["jobs"]["installed"]["test"]["reaction"] = None
    with pytest.raises(ValueError, match="reaction"):
        study.prepare(study.parse(invalid))
