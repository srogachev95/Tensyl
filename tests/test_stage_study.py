"""Replay the installed drawing across the Python, YAML, JSON and CLI interfaces."""

import json

import numpy as np
import pytest

from tensyl import study
from tensyl.study.cli import main

pytest.importorskip("numba")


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
    assert sum(s["elements"] for s in result["assembly"]["parts"].values()) == 60
    text = run.write_html(tmp_path / "complete.html").read_text()
    views = json.loads(text.split('id="data">', 1)[1].split("</script>", 1)[0])["views"]
    assert len(views) == 11 and sum(v["kind"] == "mode" for v in views) == 4
    isolated = next(v for v in views if v["name"] == "isolated" and v["kind"] == "mode")
    assert len(isolated["parts"][0]["u"]) == 61
    assert jobs["service"]["strength"]
    # Integrate the two extreme skin stresses and return actual beam
    # resultants to the skin midplane using the dimensions of the drawing.
    state = run.objects["service"].at("lower", u=0.32)
    a, b = (state.skin_stress(face=k)[:2] for k in ("inward", "outward"))
    ribs = state.recover()
    pitch = np.array([0.08, 0.12])
    force = 0.008 * (a + b) / 2 + ribs.axial_force / pitch
    moment = 0.008**2 * (b - a) / 12 + (ribs.bending_moment - 0.0125 * ribs.axial_force) / pitch
    np.testing.assert_allclose(force, state.membrane_force[:2], rtol=1.0e-10)
    np.testing.assert_allclose(moment, state.moment[:2], rtol=1.0e-10)
    liquid = jobs["service"]["liquids"]["fuel"]
    assert liquid["level"] == pytest.approx(1.9666666666666666)
    assert liquid["mass"] == pytest.approx(800 * liquid["volume"], rel=1e-12)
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


@pytest.mark.parametrize("key", ["fraction", "volume", "mass"])
def test_replace_old_inventory_with_a_prescribed_plane(key):
    raw = study.parse(study.example("stage")).model_dump()
    case = raw["stage"]["cases"]["ascent"]
    fuel = case["cavities"]["fuel"]
    level = fuel.pop("level")
    fuel[key] = 0.75
    with pytest.raises(ValueError, match="level"):
        study.parse(raw)
    del fuel[key]
    fuel["level"] = level
    case["fill_control"] = "fixed_mass"
    with pytest.raises(ValueError, match="fill_control"):
        study.parse(raw)
