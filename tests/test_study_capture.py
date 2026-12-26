"""A saved drawing must be sufficient to reconstruct one independent solve."""

import json
from io import StringIO

import numpy as np
import pytest

import tensyl as ts
from tensyl import study
from tensyl.study.cli import main

pytest.importorskip("numba")


@pytest.mark.parametrize("name", ["tank", "cap", "bend", "lands", "hydrostatic"])
def test_capture_existing_drawings(name):
    original = study.prepare(study.parse(study.example(name)))
    spec = study.capture(
        original.model,
        id="1e3",
        units=original.study.units,
        cases=original.cases.values(),
        loads=original.loads,
        probes=original.probes,
        jobs=original.study.model_dump()["jobs"],
    )
    assert study.parse(spec.yaml()) == study.parse(spec.model_dump_json(), syntax="json")
    replay = study.prepare(study.parse(spec.yaml()))
    assert replay.cases == original.cases
    assert replay.probes == original.probes
    assert replay.loads == original.loads
    assert replay.base.supports == original.base.supports
    assert replay.base.start == original.base.start and replay.base.end == original.base.end
    assert replay.model.dimensions == original.model.dimensions
    assert replay.base.assembly.pressure_volume == original.base.assembly.pressure_volume
    for key, shell in replay.base.assembly.parts.items():
        p = original.base.assembly.parts[key]
        np.testing.assert_array_equal(shell.stations, p.stations)
        np.testing.assert_array_equal(shell.wall.abd, p.wall.abd)
    if original.coupled:
        assert original.model.orders == replay.model.orders
        assert original.model.angles == replay.model.angles
        assert original.model.mass == replay.model.mass


def test_candidate_retains_independent_head_gauges_and_all_selected_cases():
    data = study.parse(study.example("tank")).model_dump()
    data["walls"]["sheet"]["offset"] = 0.0001
    job = data["jobs"]["gauges"]
    job.update(
        layout="product", cases=["fill", "external"], candidates=[5, 1], accuracy={"max_pairs": 5}
    )
    job["dimensions"]["aft.skin_thickness"] = [0.0035, 0.004]
    bound = study.prepare(study.parse(data))
    shortlist = study.run(bound, jobs="gauges").report["jobs"]["gauges"]["rows"]
    frozen = bound.candidate("gauges", 5)
    assert frozen.id.endswith("gauges / 5")
    assert frozen.jobs["fill"].controls.max_pairs == 5
    assert len(frozen.walls) == 3 and len(frozen.materials) == 1
    result = study.run(study.parse(frozen.yaml()))
    assert result.report["status"] == "computed"
    assert result.bound.base.assembly.parts["aft"].wall.offset == 0.0001
    dims = result.bound.model.dimensions
    assert dims["barrel.skin_thickness"] == 0.0022
    assert dims["aft.skin_thickness"] == 0.004 and dims["forward.skin_thickness"] == 0.003
    assert bound.model.dimensions["aft.skin_thickness"] == 0.003
    for row in shortlist[:2]:
        assert row["candidate"] == 5
        item = result.report["jobs"][row["case"]]
        assert row["mass"] == pytest.approx(result.report["assembly"]["mass"], rel=1e-14)
        assert item["stability"]["nonpositive"] == row["nonpositive_orders"]
        for key, value in item["probes"].items():
            assert value == pytest.approx(row[key], rel=1e-9)
    with pytest.raises(IndexError, match="candidate"):
        bound.candidate("gauges", 6)


def test_select_cli_outputs_input_on_success_and_keeps_errors_separate(monkeypatch, capsys):
    import sys

    args = ["select", "-", "--sweep", "gauges", "--candidate"]
    monkeypatch.setattr(sys, "stdin", StringIO(study.example("tank")))
    assert main([*args, "0"]) == 0
    chosen = study.parse(capsys.readouterr().out)
    assert study.prepare(chosen).model.dimensions["barrel.skin_thickness"] == 0.0018
    monkeypatch.setattr(sys, "stdin", StringIO(study.example("tank")))
    assert main([*args, "3", "--json"]) == 1
    streams = capsys.readouterr()
    assert not streams.out
    assert "candidate" in json.loads(streams.err)["error"]["message"]


def test_capture_ring_and_reject_unmatched_actions():
    model = study.prepare(study.parse(study.example("tank"))).base.fourier(orders=(0, 2))
    action = ts.RingLoad(order=2, cosine=(20.0, -60.0, 0.0), at=ts.Joint("aft", "barrel"))
    case = ts.Case(name="ring")
    s = study.capture(model, id="check", units="SI", cases=[case], loads={"ring": [action]})
    assert study.prepare(study.parse(s.yaml())).loads == {"ring": (action,)}
    with pytest.raises(ValueError, match="unknown cases"):
        study.capture(model, id="check", units="SI", loads={"ring": [action]})
    with pytest.raises(ValueError, match="Duplicate"):
        study.capture(model, id="check", units="SI", cases=[case, case])


def _model(section):
    return ts.Assembly(
        {"shell": ts.Shell(wall=section, surface=ts.Cylinder(1.2, 3.5), elements=12)}
    ).prepare(start=ts.Edge.clamped(), end=ts.Edge(), quadrature=6)


def test_supplied_section_keeps_resultants_and_rejects_member_probes():
    source = study.prepare(study.parse(study.example("tank"))).sections["grid"]
    m = _model(ts.Section(source.abd))
    case = ts.Case(name="compress", axial_force=-20000.0)
    doc = study.capture(m, id="import", units="SI", cases=[case])
    state = study.prepare(study.parse(doc.yaml())).model.solve(case).at("shell", u=0.3)
    np.testing.assert_allclose(
        state.membrane_force, m.solve(case).at("shell", u=0.3).membrane_force
    )
    with pytest.raises(ts.MissingFeature):
        state.rib_stress()


def test_biased_laminate_preserves_thermal_recovery_and_offsets():
    mat = ts.OrthotropicPlyMaterial(125e9, 10e9, 4e9, 0.3, 5e9, 4e9, alpha1=2e-6, alpha2=18e-6)
    section = ts.Wall(
        ts.Sheet(0.002, mat, angle=np.deg2rad(42), name="bias"),
        ts.Sheet(0.003, ts.IsotropicMaterial(70e9, 0.31, alpha=22e-6)),
        offset=-0.002,
    )
    model = _model(section)
    case = ts.Case(name="cold", delta_temperature=-5.0)
    s = study.capture(model, id="mixed", units="SI", cases=[case])
    text = s.yaml()
    assert "offset: -0.002" in text
    live = study.run(study.parse(text)).objects["cold"]
    np.testing.assert_allclose(
        live.at("shell", u=0.4).sheet_stress(axes="material"),
        model.solve(case).at("shell", u=0.4).sheet_stress(axes="material"),
        rtol=2e-11,
        atol=1e-6,
    )
    bad = s.model_dump()
    bad["walls"]["wall1"]["thermal"] = [0.0] * 6
    with pytest.raises(ValueError, match="thermal"):
        study.parse(bad)


def test_saved_skin_retains_ply_offsets_and_thermal_response():
    metal = ts.IsotropicMaterial(70e9, 0.3, alpha=23e-6, density=2700.0)
    section = ts.Wall(ts.Sheet(0.001, metal), ts.Sheet(0.002, metal), offset=-0.0015)
    tube = ts.Shell(surface=ts.Cylinder(1.0, 2.0), wall=section, elements=4)
    m = ts.Assembly({"tube": tube}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    case = ts.Case(name="heat", delta_temperature=15)
    stored = study.capture(m, id="ply", units="SI", cases=[case])
    replay = study.prepare(study.parse(stored.yaml())).model

    def stresses(model):
        return model.solve(case).at("tube", u=0.5).sheet_stress()

    np.testing.assert_allclose(stresses(replay), stresses(m), atol=1e-6)
