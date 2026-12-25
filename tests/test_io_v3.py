from __future__ import annotations

import json
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from tensyl import (
    BeamSection,
    CanonicalUnitCell,
    EnergyHomogenizer,
    IsotropicMaterial,
    ThermalResultants,
    isotropic_plate,
    unidirectional_cell,
)
from tensyl.io import SchemaError, from_json, from_schema, from_yaml, to_json, to_schema, to_yaml


def _cell() -> CanonicalUnitCell:
    return unidirectional_cell(
        skin=isotropic_plate(IsotropicMaterial(E=100, nu=0.3, density=2), 0.1),
        member_section=BeamSection(
            EA=10, EIy=2, EIz=3, GJ=1, thermal_expansion=1e-5, mass_per_length=0.4
        ),
        spacing=2,
        axial_eccentricity=0.2,
    )


def test_v3_cell_round_trip_retains_inputs_geometry_and_recomputed_result() -> None:
    cell = _cell()
    payload = to_schema(cell)
    assert payload["schema_version"] == 3
    assert payload["artifact_type"] == "canonical_unit_cell"
    for restored in (from_schema(payload), from_json(to_json(cell)), from_yaml(to_yaml(cell))):
        assert isinstance(restored, CanonicalUnitCell)
        assert restored.skin == cell.skin
        assert restored.members == cell.members
        assert restored.geometry == cell.geometry
        np.testing.assert_array_equal(
            EnergyHomogenizer().compute(restored).stiffness.C8,
            EnergyHomogenizer().compute(cell).stiffness.C8,
        )
        assert to_schema(restored) == payload

    without_drawing = replace(cell, geometry=None)
    assert to_schema(from_json(to_json(without_drawing))) == to_schema(without_drawing)


def test_v3_thermal_round_trip() -> None:
    thermal = ThermalResultants(np.array([1.0, 2.0, 3.0]), np.array([4.0, 5.0, 6.0])).rotate(0.3)
    assert from_yaml(to_yaml(thermal)) == thermal
    assert from_json(to_json(thermal)) == thermal


def test_v2_is_readable_but_cannot_claim_new_artifact_types() -> None:
    payload = to_schema(_cell().skin)
    payload["schema_version"] = 2
    restored = from_schema(payload)
    assert restored == _cell().skin
    assert to_schema(restored)["schema_version"] == 3
    payload = to_schema(_cell())
    payload["schema_version"] = 2
    with pytest.raises(SchemaError, match="version 2"):
        from_schema(payload)


def test_cell_schema_refuses_unknown_fields_bad_numbers_and_indices() -> None:
    base = to_schema(_cell())
    malformed = []
    payload = deepcopy(base)
    payload["payload"]["members"][0]["section"]["EA"] = True
    malformed.append(payload)
    payload = deepcopy(base)
    payload["payload"]["members"][0]["section"]["surprise"] = 5
    malformed.append(payload)
    payload = deepcopy(base)
    payload["payload"]["geometry"]["edges"][0]["start"] = 999
    malformed.append(payload)
    for payload in malformed:
        with pytest.raises(SchemaError):
            from_schema(payload)


def _archive():
    path = Path(__file__).parent / "data" / "external_workflows" / "v3_abd_atlas.json"
    return json.loads(path.read_text())


def test_atlas_schema_refuses_stale_digest_and_unknown_surface_parameters() -> None:
    payload = _archive()
    payload["payload"]["stiffnesses"][0][0]["tangent_c8"][0][0] += 1
    with pytest.raises(SchemaError, match="digest"):
        from_schema(payload)
    payload = _archive()
    payload["payload"]["surface"]["parameters"]["radius"] = 1
    with pytest.raises(SchemaError, match="parameters"):
        from_schema(payload)


def test_atlas_schema_revalidates_grid_shape_and_sample_frame() -> None:
    payload = _archive()
    payload["payload"]["u_values"] = [0, 0]
    with pytest.raises(SchemaError, match="increasing"):
        from_schema(payload)
    payload = _archive()
    payload["payload"]["stiffnesses"].pop()
    with pytest.raises(SchemaError, match="shape"):
        from_schema(payload)
    payload = _archive()
    payload["payload"]["stiffnesses"][0][0]["frame"]["e1"] = [0, 1, 0]
    payload["payload"]["stiffnesses"][0][0]["frame"]["e2"] = [-1, 0, 0]
    with pytest.raises(SchemaError, match="frame"):
        from_schema(payload)


def test_v3_frozen_artifacts_remain_readable() -> None:
    root = Path(__file__).parent / "data" / "external_workflows"
    for name in ("canonical_unit_cell", "abd_atlas", "thermal_resultants"):
        payload = json.loads((root / f"v3_{name}.json").read_text())
        restored = from_schema(payload)
        assert to_schema(restored)["payload"] == payload["payload"]


def test_grid_is_an_archive_of_samples():
    from tensyl.io import StoredGrid

    data = from_schema(_archive())
    assert isinstance(data, StoredGrid)
    assert data.metadata["tensyl_version"] == "0.3.1"
    assert data.stiffnesses[0][0].C8.shape == (8, 8)
    assert not hasattr(data, "stiffness_at")


@pytest.mark.parametrize("source", ["rve", "direct_ec"])
def test_retired_methods_are_read_as_imports(source):
    from tensyl import HomogenizationResult

    data = to_schema(EnergyHomogenizer().compute(_cell()))
    data["payload"]["source"] = source
    value = from_schema(data)
    assert isinstance(value, HomogenizationResult)
    assert value.source == "imported" and value.diagnostics["legacy_source"] == source
