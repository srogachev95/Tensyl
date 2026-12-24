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
    pytest.importorskip("jax")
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
