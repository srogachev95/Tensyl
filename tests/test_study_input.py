"""Strict input, identity and preparation, including the base installation."""

from __future__ import annotations

import json

import pytest
import yaml
from pydantic import ValidationError

import tensyl as ts
from tensyl.io import to_schema
from tensyl.study import Study, example, parse, prepare, read


def test_study_strict_schema_and_flat_section(tmp_path):
    assert Study.model_json_schema()["additionalProperties"] is False
    s = parse(example("section"))
    assert parse(example("section").replace("70000000000", "70e9")) == s
    p = tmp_path / "metal.json"
    p.write_text(s.model_dump_json())
    assert read(p) == s
    p = p.with_suffix(".yaml")
    p.write_text(example("section"))
    assert read(p) == s
    bound = prepare(s)
    assert bound.model is None and bound.sections["inward"].B[0, 0] < 0.0
    assert bound.sections["plate"].A[0, 0] == pytest.approx(70e9 * 0.002 / (1 - 0.33**2))
    assert bound.sections["plate"].areal_mass == pytest.approx(5.4)

    payload = s.model_dump()
    data = payload["walls"]["plate"]
    data["unexpected"] = 1
    with pytest.raises(ValidationError, match="unexpected"):
        parse(payload)
    data.pop("unexpected")
    for bad in (True, "0.002", float("nan"), float("inf"), -1):
        data["thickness"] = bad
        with pytest.raises(ValidationError):
            parse(payload)
    with pytest.raises(ValueError, match="example"):
        example("../secret")


def test_inline_matrix_preserves_only_known_capabilities():
    plate = ts.isotropic_plate(ts.IsotropicMaterial(70e9, 0.3), 0.006)
    study = parse(
        {
            "id": "bare",
            "units": "SI",
            "format": "tensyl.study/v1",
            "walls": {"plain": {"kind": "artifact", "data": to_schema(plate)}},
        }
    )
    section = prepare(study).sections["plain"]
    assert section.A[0, 0] == pytest.approx(plate.A[0, 0])
    assert "skin_stress" not in section.capabilities
    spec = study.model_dump()
    spec["walls"]["plain"]["data"]["units"] = {"length": "in"}
    with pytest.raises(ValueError, match="length"):
        prepare(parse(spec))


def test_duplicate_keys_unsafe_tags_and_missing_units():
    for text, syntax in [('{"id":"foo","id":"bar"}', "json"), ("x: 1\nx: 2", "yaml")]:
        with pytest.raises(ValueError, match="Duplicate key"):
            parse(text, syntax="json" if syntax == "json" else "yaml")
    with pytest.raises(yaml.YAMLError):
        parse("key: !!python/name:os.getcwd")
    with pytest.raises(ValueError, match="aliases"):
        parse("key: &item 1\ncopy: *item")
    data = json.loads(parse(example()).model_dump_json())
    del data["units"]
    with pytest.raises(ValidationError, match="units"):
        parse(data)


def test_shell_identity_and_references():
    pytest.importorskip("numba")
    tank = prepare(parse(example()))
    assert tank.base.free_dofs == 962
    assert tank.base.assembly.mass == pytest.approx(516.7417260)
    assert tank.base.assembly.parts["barrel"].section is tank.sections["grid"]
    assert len(tank.sweeps["gauges"]) == 3
    assert prepare(parse(example("bend"))).coupled

    def broken(change, reason):
        data = parse(example()).model_dump()
        change(data)
        with pytest.raises(ValueError, match=reason):
            prepare(parse(data))

    broken(lambda x: x["parts"][0].update(wall="missing"), "Unknown wall")
    broken(lambda x: x["parts"][0].update(name="barrel"), "unique name")
    broken(lambda x: x["walls"]["grid"]["rings"].update(width=0.2), "walls.grid")
    broken(lambda x: x["probes"]["tip"].update(part="aft"), "probes.tip")
    broken(lambda x: x["jobs"]["service"].update(case="new"), "jobs.service")
    broken(lambda x: x["jobs"]["gauges"].update(candidates=[3]), "candidate")
    broken(lambda x: x["cases"]["fill"].update(caps=True), "cases.fill")

    d = parse(example("bend")).model_dump()
    d["harmonics"]["orders"] = [0, 2]
    with pytest.raises(ValueError, match="order 1"):
        prepare(parse(d))


def test_section_study_round_trips_without_a_mesh(tmp_path):
    from tensyl import study

    metal = ts.IsotropicMaterial(70e9, 0.3, density=2700.0, alpha=2.1e-5)
    laminate = ts.prepare(
        ts.Skin.laminate([ts.Ply(metal, 0.001), ts.Ply(metal, 0.002)], offset=0.001)
    )
    cell = prepare(parse(example("section"))).sections["inward"].cell
    for section in (
        laminate,
        ts.prepare(cell),
        ts.prepare(ts.Skin(material=metal, thickness=0.003)),
    ):
        record = study.capture(section, id="panel", units="SI")
        text = record.yaml()
        assert "tensyl.external_workflow" not in text
        assert "tensyl.study/v1" in text
        path = tmp_path / "wall.yaml"
        path.write_text(text)
        for replay in (read(path), parse(record.model_dump_json(), syntax="json")):
            bound = prepare(replay)
            assert bound.model is None
            wall = bound.sections["wall1"]
            assert wall.capabilities == section.capabilities
            assert wall.areal_mass == pytest.approx(section.areal_mass)
            assert pytest.approx(section.B) == wall.B
            assert wall.layers == section.layers
            if section.thermal is not None:
                assert pytest.approx(section.thermal.N_T) == wall.thermal.N_T
    with pytest.raises(ValueError, match="shell model"):
        study.capture(laminate, id="panel", units="SI", cases=[ts.Case("service")])


def test_case_and_accuracy_fields_follow_the_drawing():
    from dataclasses import fields

    from tensyl.study import schema

    public = {f.name for f in fields(ts.Case) if f.init and not f.name.startswith("_")}
    assert (
        public == {"name"} | schema.Case.model_fields.keys() | schema.StageCase.model_fields.keys()
    )
    assert schema.Accuracy.model_validate({}).model_dump() == {
        f.name: f.default for f in fields(ts.Accuracy)
    }
    with pytest.raises(ValidationError):
        schema.Case.model_validate({"pressure": "1"})
    with pytest.raises(ValidationError):
        schema.StageCase.model_validate({"pressure": 1})
