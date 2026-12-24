"""Read the actual standalone artifact and compare it with public field queries."""

import base64
import json

import numpy as np
import pytest

import tensyl as ts
from tensyl import study
from tensyl.study.cli import main


def payload(path):
    text = path.read_text()
    assert "/*data*/" not in text and "/*style*/" not in text
    assert "<script src=" not in text and "fetch(" not in text and "default-src 'none'" in text
    return json.loads(text.split('id="data">', 1)[1].split("</script>", 1)[0])


def array(blob):
    return np.frombuffer(base64.b64decode(blob), dtype="<f8")


def test_no_shell_installation_required_for_wall_html(tmp_path, capsys):
    d = study.parse(study.example("section")).model_dump()
    d["id"] = "</script><script>alert('unsafe')</script>"
    src = tmp_path / "wall.json"
    src.write_text(json.dumps(d))
    dest = tmp_path / "wall.html"
    assert main(["run", str(src), "--html", str(dest), "--format", "json"]) == 0
    assert d["id"] not in dest.read_text()
    data = payload(dest)
    assert data["title"] == d["id"]
    assert data["report"] == json.loads(capsys.readouterr().out)
    assert data["views"] == []
    with pytest.raises(ValueError, match="html"):
        study.run(study.parse(d)).write_html(src)
    assert json.loads(src.read_text()) == d


def test_sampling_preserves_member_fields_one_sided_limits_and_mode_phases(tmp_path):
    pytest.importorskip("jax")
    run = study.run(study.parse(study.example("tank")), jobs=["service", "vacuum"])
    data = payload(run.write_html(tmp_path / "tank.html"))
    assert data["report"] == run.report
    fill, mode = data["views"]
    key = next(
        k
        for k, s in fill["fields"].items()
        if s["key"] == "axial_stress" and "inward" in s["label"] and "stringer" in s["label"]
    )
    aft, barrel, _ = fill["parts"]
    assert key not in aft["values"]
    assert barrel["x"][0] == aft["x"][-1]
    assert barrel["u"][3] == barrel["u"][4]
    expected = (
        run.objects["service"]
        .sample("barrel")
        .recover()
        .axial_stress(member="stringer", fiber="inward")
    )
    values = array(barrel["values"][key])
    np.testing.assert_array_equal(values, expected.ravel())
    assert values[3] != values[4]
    q = array(mode["parts"][1]["coefficients"]).reshape((-1, 3, 3))
    theta = 0.245
    series = q @ [1.0, np.cos(5 * theta), np.sin(5 * theta)]
    witness = run.objects["vacuum"].modes[0]
    np.testing.assert_allclose(series, witness.at(theta)[40:121], rtol=1e-13, atol=1e-15)
    assert mode["order"] == 5 and mode["resolution"][1]["findings"]


def test_two_phase_solution_is_portable_without_a_study(tmp_path):
    pytest.importorskip("jax")
    spec = study.prepare(study.parse(study.example("bend")))
    result = spec.model.solve(spec.cases["bend"], loads=spec.loads["bend"])
    page = ts.write_html(tmp_path / "inspection.htm", result, title="Local", units="SI", angles=45)
    data = payload(page)
    assert data["report"] is None
    view = data["views"][0]
    assert view["angles"] == 45 and view["orders"] == list(range(7))
    y = array(view["parts"][0]["values"]["N11"]).reshape((-1, 4, 45))
    s = result.at("tube", u=0.5, theta=2 * np.pi * np.arange(45) / 45, side="right")
    np.testing.assert_allclose(y[16, 0], s.membrane_force[:, 0], rtol=1e-10, atol=1e-6)
    with pytest.raises(TypeError, match="solutions"):
        ts.write_html(tmp_path / "bad.html", spec.base, units="SI")
