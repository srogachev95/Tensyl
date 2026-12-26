"""Strict file boundaries protect the order, sign and units of the stiffness."""

import json
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts
from tensyl import io

fixtures = Path(__file__).parent / "data/external_workflows"


@pytest.mark.parametrize("fmt", ["json", "yaml"])
def test_file(tmp_path, fmt):
    path = tmp_path / f"panel.{fmt}"
    section = ts.Section(
        np.eye(6),
        thermal=np.zeros(6),
        shear=[2.0, 4.0],
        height=0.02,
        areal_mass=0.8,
        pitch=[1.0, 0.0],
    )
    getattr(io, "write_" + fmt)(section, path, units={"length": "m"})
    copy = getattr(io, "read_" + fmt)(path)
    assert type(copy) is ts.Section
    assert io.to_schema(copy) == io.to_schema(section)
    assert io.to_schema(copy)["schema_version"] == 4


@pytest.mark.parametrize(
    "key,bad",
    [
        ("schema_name", "unknown"),
        ("schema_version", 5),
        ("artifact_type", "wall"),
        ("extra", 1),
        ("units", []),
    ],
)
def test_envelope(key, bad):
    data = io.to_schema(ts.Section(np.eye(6)))
    with pytest.raises(io.SchemaError):
        io.from_schema(data | {key: bad})


@pytest.mark.parametrize("bad", [True, "3", np.nan, np.inf, None])
def test_invalid_entry(bad):
    data = io.to_schema(ts.Section(np.eye(6)))
    data["payload"]["abd"][1][1] = bad
    with pytest.raises(io.SchemaError, match="abd"):
        io.from_schema(data)


def test_material_and_dimension_checks():
    wall = ts.Wall(ts.Sheet(0.1, ts.IsotropicMaterial(10.0, 0.2)))
    data = io.to_schema(wall)
    data["payload"]["materials"]["material1"]["E"] = True
    with pytest.raises(io.SchemaError, match="finite"):
        io.from_schema(data)
    with pytest.raises(io.SchemaError, match="scalar"):
        io.to_schema(wall.resize(skin_thickness=[0.1, 0.2]))
    with pytest.raises(io.SchemaError, match="units"):
        io.to_schema(wall, units={"length": object()})


@pytest.mark.parametrize("bad", ["[0]", "NaN", '{"x": Infinity}', "null", "{"])
def test_json_errors(bad):
    with pytest.raises(io.SchemaError):
        io.from_json(bad)


@pytest.mark.parametrize("bad", ["[1,2]", "!!python/object:os.system {}", "null", "{"])
def test_yaml_errors(bad):
    with pytest.raises(io.SchemaError):
        io.from_yaml(bad)


@pytest.mark.parametrize("kind", ["abd_stiffness", "homogenization_result"])
@pytest.mark.parametrize("version", [2, 3])
def test_prior_stiffnesses(version, kind):
    path = fixtures / f"v2_{kind}.json"
    data = json.loads(path.read_text())
    values = data["payload"]
    if kind == "homogenization_result":
        values = values["stiffness"]
    data["schema_version"] = version
    for copy in [io.from_schema(data), io.read_yaml(path.with_suffix(".yaml"))]:
        assert type(copy) is ts.Section
        c = np.array(values["tangent_c8"])
        np.testing.assert_array_equal(copy.abd, c[:6, :6])
        assert copy.areal_mass == values["areal_mass"]
        assert copy.thermal is None
    values["tangent_c8"][6][7] = values["tangent_c8"][7][6] = 0.1
    assert io.from_schema(data).shear is None
    values["strain_convention"]["engineering_shear"] = False
    with pytest.raises(io.SchemaError, match="engineering_shear"):
        io.from_schema(data)


def test_old_incompatible_axes_and_coupling():
    data = json.loads((fixtures / "v2_abd_stiffness.json").read_text())
    values = data["payload"]
    values["frame"]["n"][2] = -1.0
    with pytest.raises(io.SchemaError, match="frame"):
        io.from_schema(data)
    values["frame"]["n"][2] = 1.0
    values["tangent_c8"][6][0] = 0.4
    with pytest.raises(io.SchemaError, match="symmetric"):
        io.from_schema(data)


@pytest.mark.parametrize("name", ["canonical_unit_cell", "abd_atlas", "thermal_resultants"])
def test_retired_artifact_has_an_exit(name):
    with pytest.raises(io.SchemaError, match="Open this file with Tensyl 0.4") as error:
        io.read_json(fixtures / f"v3_{name}.json")
    if name != "thermal_resultants":
        assert str(error.value) == "Open this file with Tensyl 0.4 and export its stiffness."
