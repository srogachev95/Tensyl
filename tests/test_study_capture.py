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
        np.testing.assert_array_equal(shell.section.abd, p.section.abd)
    if original.coupled:
        assert original.model.orders == replay.model.orders
        assert original.model.angles == replay.model.angles
        assert original.model.mass == replay.model.mass


def test_candidate_retains_independent_head_gauges_and_all_selected_cases():
    data = study.parse(study.example("tank")).model_dump()
    data["walls"]["sheet"]["context"] = {"response_length": 0.55}
    job = data["jobs"]["gauges"]
    job.update(
        layout="product", cases=["fill", "external"], candidates=[5, 1], accuracy={"max_pairs": 5}
    )
    job["dimensions"]["aft.thickness"] = [0.0035, 0.004]
    bound = study.prepare(study.parse(data))
    shortlist = study.run(bound, jobs="gauges").report["jobs"]["gauges"]["rows"]
    frozen = bound.candidate("gauges", 5)
    assert frozen.id.endswith("gauges / 5")
    assert frozen.jobs["fill"].controls.max_pairs == 5
    assert len(frozen.walls) == 3 and len(frozen.materials) == 1
    result = study.run(study.parse(frozen.yaml()))
    assert result.report["status"] == "computed"
    assert result.bound.base.assembly.parts["aft"].section.context.response_length == 0.55
    dims = result.bound.model.dimensions
    assert dims["barrel.skin_thickness"] == 0.0022
    assert dims["aft.thickness"] == 0.004 and dims["forward.thickness"] == 0.003
    assert bound.model.dimensions["aft.thickness"] == 0.003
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
        {"shell": ts.Shell(section=section, surface=ts.Cylinder(1.2, 3.5), elements=12)}
    ).prepare(start=ts.Edge.clamped(), end=ts.Edge(), quadrature=6)


def test_all_gallery_drawings_preserve_layer_and_member_profiles_in_solver():
    import runpy
    from pathlib import Path

    gallery = runpy.run_path(
        str(Path(__file__).parents[1] / "docs/examples/scripts/pattern_gallery.py")
    )
    case = ts.Case(name="compress", axial_force=-20000.0)
    for pattern in gallery["build_patterns"]():
        section = ts.prepare(
            pattern.cell, context=ts.ValidityContext(min_radius=1.2, response_length=1.0)
        )
        model = _model(section)
        original = model.solve(case)
        drawing = study.capture(model, id=pattern.slug, units="SI", cases=[case])
        run = study.run(study.parse(drawing.yaml()))
        assert run.report["status"] == "computed"
        solved = run.objects["compress"]
        assert run.bound.base._mesh.quadrature == 6
        state = solved.at("shell", u=0.5)
        assert state.section.context == section.context
        assert state.section.layers == section.layers
        assert state.section.capabilities == section.capabilities
        expected = original.at("shell", u=0.5)
        np.testing.assert_allclose(state.ply_stress(), expected.ply_stress(), rtol=1e-11, atol=1e-6)
        stresses = state.recover().axial_stress(fiber="inward")
        for index, m in enumerate(pattern.cell.members):
            c, s = np.cos(m.angle_rad), np.sin(m.angle_rad)
            z = m.axial_eccentricity + m.section.profile.z_min
            strain = expected.strain_at(z) @ [c * c, s * s, s * c]
            assert stresses[index] == pytest.approx(70e9 * strain, rel=1e-10, abs=1e-6)
        assert solved.stability(orders=range(5)).positive_definite


def test_editing_profiles_or_layers_cannot_bypass_the_recovery_checks():
    point = study.prepare(study.parse(study.example("tank"))).sections["grid"].cell
    assert point is not None
    wall = ts.prepare(point)
    drawing = study.capture(_model(wall), id="import", units="SI")
    for fn, match in [
        (lambda d: d["layers"][0].update(inward=0.1), "do not reproduce"),
        (lambda d: d["profiles"].pop(), "one profile"),
        (lambda d: d["profiles"][0].update(area=1.0), "different moduli"),
    ]:
        data = drawing.model_dump()
        fn(data["walls"]["wall1"])
        with pytest.raises(ValueError, match=match):
            study.prepare(study.parse(data))


def test_biased_laminate_preserves_thermal_recovery_and_offsets():
    mat = ts.OrthotropicPlyMaterial(125e9, 10e9, 4e9, 0.3, 5e9, 4e9, alpha1=2e-6, alpha2=18e-6)
    plate = ts.laminate_plate(
        [
            ts.Ply.from_degrees(mat, 0.002, 42, "bias"),
            ts.Ply(ts.IsotropicMaterial(70e9, 0.31, alpha=22e-6), 0.003),
        ]
    )
    section = ts.prepare(
        ts.shift_reference_surface(plate, 0.002), context=ts.ValidityContext(min_radius=np.inf)
    )
    model = _model(section)
    case = ts.Case(name="cold", delta_temperature=-5.0)
    s = study.capture(model, id="mixed", units="SI", cases=[case])
    text = s.yaml()
    assert "min_radius: flat" in text
    live = study.run(study.parse(text)).objects["cold"]
    np.testing.assert_allclose(
        live.at("shell", u=0.4).ply_stress(axes="material"),
        model.solve(case).at("shell", u=0.4).ply_stress(axes="material"),
        rtol=2e-11,
        atol=1e-6,
    )
    bad = s.model_dump()
    bad["walls"]["wall1"]["thermal"]["N_T"][1] += 1.0
    with pytest.raises(ValueError, match="disagree"):
        study.prepare(study.parse(bad))


def test_saved_skin_retains_ply_offsets_and_thermal_response():
    metal = ts.IsotropicMaterial(70e9, 0.3, alpha=23e-6, density=2700.0)
    skin = ts.Skin.laminate([ts.Ply(metal, 0.001), ts.Ply(metal, 0.002)], offset=-0.0015)
    section = ts.prepare(skin)
    tube = ts.Shell(surface=ts.Cylinder(1.0, 2.0), section=section, elements=4)
    m = ts.Assembly({"tube": tube}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    case = ts.Case(name="heat", delta_temperature=15)
    stored = study.capture(m, id="ply", units="SI", cases=[case])
    replay = study.prepare(study.parse(stored.yaml())).model

    def stresses(model):
        return model.solve(case).at("tube", u=0.5).ply_stress()

    np.testing.assert_allclose(stresses(replay), stresses(m), atol=1e-6)
