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
    pytest.importorskip("numba")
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
    pytest.importorskip("numba")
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


def test_regional_readings_match_the_two_limits_and_a_linear_prediction(tmp_path):
    pytest.importorskip("numba")
    run = study.run(study.parse(study.example("lands")))
    views = payload(run.write_html(tmp_path / "zoned.html"))["views"]
    nonlinear, *families, linear, mode = views
    assert [a["family"] for a in families] == [0, 1, 2, 3]
    report = run.checks["service"]
    assert [a["family"] for a in families if a["governing"]] == [report.family]
    for k, a in enumerate(families):
        assert a["method"] == "family" and a["factor"] is None
        assert a["ratio"] == report.modes[k].ratio
        q = array(a["parts"][0]["coefficients"])
        np.testing.assert_array_equal(q, report.modes[k].coefficients.ravel())
    separate = ts.write_html(tmp_path / "sector.html", report, units="in-lbf")
    assert len(payload(separate)["views"]) == len(families)
    assert mode["method"] == "frozen" and mode["order"] == 12
    assert mode["factor"] == run.checks["proportional"].factor
    for result, view in zip(run.objects.values(), (nonlinear, linear), strict=True):
        part = view["parts"][0]
        angles = array(part["theta"]).reshape(len(part["u"]), -1)
        field = array(part["values"]["N11"]).reshape(angles.shape)
        i = part["u"].index(0.5) + 1  # right element limit
        j = part["regions"].index("acreage")
        assert angles[i, j // 2] == 0
        assert angles[i, j - 1] == pytest.approx(angles[i, j], abs=1.0e-14)
        assert angles[i, j] == pytest.approx(2 / 107.95, abs=1.0e-14)
        for pos in (j - 1, j):
            probe = result.at("wall", u=0.5, theta=angles[i, pos], region=part["regions"][pos])
            assert field[i, pos] == pytest.approx(probe.membrane_force[0], rel=1.0e-12)
        assert field[i, j - 1] < 2 * field[i, j]
        assert part["pickup"][i] == pytest.approx(
            result.pickup("wall", u=0.5)["pickup"][0], rel=1.0e-12
        )
        for code, channel in view["fields"].items():
            if channel["group"] == "Member":
                assert code not in part["region_fields"]["land"]
                assert code in part["region_fields"]["acreage"]
    assert field.shape[1] == part["angles"]


def test_traced_branch_and_its_first_loss_are_distinct_views(tmp_path):
    pytest.importorskip("numba")
    run = study.run(study.parse(study.example("cap")))
    a, b, mode = payload(run.write_html(tmp_path / "cap.html"))["views"]
    assert [a["at"], b["at"]] == ["Turn 1", "Turn 2"]
    assert mode["factor"] < b["path_factor"] < a["path_factor"]
    assert mode["method"] == "path" and mode["order"] == 2
    loss = run.checks["snap"]
    assert [mode["lower"], mode["upper"]] == [loss.before.factor, loss.after.factor]
    # A study labels views by job, a standalone path by increment.
    assert mode["name"] == "snap"
    standalone = payload(ts.write_html(tmp_path / "loss.html", loss, units="SI"))
    assert standalone["views"] == [dict(mode, name="outside")]


def test_enriched_mode_reconstructs_the_physical_displacement(tmp_path):
    pytest.importorskip("numba")
    from tests.test_accuracy import models

    chain, _ = models(contrast=1.25)
    case = ts.Case(name="compression", axial_force=-1.0e6, caps=True)
    job = dict(
        kind="solve",
        geometry="linear",
        case=case.name,
        accuracy={"max_pairs": 2},
        linear_buckling={"through": 6},
    )
    source = study.capture(chain, id="edge", units="SI", cases=[case], jobs={"frozen": job})
    result = study.run(study.parse(source.yaml()))
    data = payload(result.write_html(tmp_path / "edge.html"))
    view = data["views"][-1]
    n, width = view["angles"], view["columns"]
    saved = data["report"]["jobs"]["frozen"]["linear_buckling"]
    assert saved["status"] == "unresolved_equilibrium"
    assert saved["factor"] is view["factor"] is None and saved["reciprocal"] > 0
    assert saved["basis"] == view["angular"]
    assert saved["basis"]["knots"] and saved["edge_fraction"] >= 0
    phi = array(view["basis"]).reshape(n, width)
    q = array(view["parts"][0]["coefficients"]).reshape(-1, 3, width)
    field = np.einsum("ak,ijk->aij", phi, q)
    mode = result.checks["frozen"]
    np.testing.assert_allclose(
        field, mode.at(np.arange(n) * (2 * np.pi / n)), rtol=1.0e-10, atol=1.0e-12
    )
