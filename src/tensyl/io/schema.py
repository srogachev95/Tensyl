"""Versioned solver-neutral schema for external workflows."""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from os import PathLike
from pathlib import Path
from typing import Any, Literal, cast

import numpy as np
import yaml
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    ValidationError,
    field_validator,
    model_validator,
)

from tensyl._version import tensyl_version
from tensyl.io._wall import DrawingInput, SectionInput, record
from tensyl.materials import IsotropicMaterial, OrthotropicPlyMaterial
from tensyl.wall import Section, Wall

SCHEMA_NAME = "tensyl.external_workflow"
SCHEMA_VERSION = 4
type WorkflowObject = Section
type PlainYaml = None | str | bool | int | float | list[PlainYaml] | dict[str, PlainYaml]


class SchemaError(ValueError):
    """Raised when an external-workflow payload is malformed."""


class _SchemaModel(BaseModel):
    # External artifacts should fail loudly when they carry unexpected keys.
    # That keeps schema drift visible instead of quietly dropping data.
    model_config = ConfigDict(extra="forbid")


def _validation_error(exc: ValidationError) -> SchemaError:
    # Pydantic's nested error objects are precise but noisy for callers. Flatten
    # them into one stable SchemaError message with field paths intact.
    message = "; ".join(
        f"{'.'.join(str(part) for part in error['loc'])}: {error['msg']}" for error in exc.errors()
    )
    if not message:
        message = "invalid schema payload."
    return SchemaError(message)


def _plain_yaml_value(value: Any, *, path: str) -> PlainYaml:
    # Only plain JSON/YAML scalars, lists, and string-keyed mappings are allowed
    # in metadata-like fields. This keeps artifacts safe-YAML compatible and
    # solver-neutral.
    if value is None or isinstance(value, (str, bool)):
        return value
    if isinstance(value, int) and not isinstance(value, bool):
        return int(value)
    if isinstance(value, float):
        if not np.isfinite(value):
            msg = f"{path} must be finite."
            raise ValueError(msg)
        return value
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        checked = float(value)
        if not np.isfinite(checked):
            msg = f"{path} must be finite."
            raise ValueError(msg)
        return checked
    if isinstance(value, Mapping):
        result: dict[str, PlainYaml] = {}
        for key, item in value.items():
            if not isinstance(key, str):
                msg = f"{path} mapping keys must be strings."
                raise ValueError(msg)
            result[key] = _plain_yaml_value(item, path=f"{path}.{key}")
        return result
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
        return [_plain_yaml_value(item, path=f"{path}[]") for item in value]
    msg = f"{path} is not YAML-schema compatible."
    raise ValueError(msg)


def _plain_yaml_mapping(
    value: Mapping[str, Any] | None,
    *,
    path: str,
) -> dict[str, PlainYaml] | None:
    if value is None:
        return None
    return cast(dict[str, PlainYaml], _plain_yaml_value(value, path=path))


def _finite_float(value: Any, *, path: str) -> float:
    # bool is an int subclass in Python, but accepting True as 1.0 in mechanics
    # data would be a very unhelpful kind of permissive.
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        msg = f"{path} must be a finite number."
        raise ValueError(msg)
    checked = float(value)
    if not np.isfinite(checked):
        msg = f"{path} must be finite."
        raise ValueError(msg)
    return checked


def _finite_vector(value: Any, *, length: int, path: str) -> list[float]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes, bytearray)):
        msg = f"{path} must be a sequence."
        raise ValueError(msg)
    if len(value) != length:
        msg = f"{path} must have length {length}."
        raise ValueError(msg)
    return [_finite_float(item, path=f"{path}[]") for item in value]


def _finite_matrix(value: Any, *, shape: tuple[int, int], path: str) -> list[list[float]]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes, bytearray)):
        msg = f"{path} must be a sequence of rows."
        raise ValueError(msg)
    rows, cols = shape
    if len(value) != rows:
        msg = f"{path} must have {rows} rows."
        raise ValueError(msg)
    return [
        _finite_vector(row, length=cols, path=f"{path}[{index}]") for index, row in enumerate(value)
    ]


class ProducerSchema(_SchemaModel):
    name: str
    version: str

    @classmethod
    def from_tensyl(cls) -> ProducerSchema:
        return cls(name="tensyl", version=tensyl_version())


class FrameSchema(_SchemaModel):
    """Serialized local right-handed frame."""

    e1: list[float]
    e2: list[float]
    n: list[float]
    label: str

    @field_validator("e1", "e2", "n", mode="before")
    @classmethod
    def _validate_vector(cls, value: Any) -> list[float]:
        return _finite_vector(value, length=3, path="frame vector")

    @model_validator(mode="after")
    def check_axes(self):
        basis = np.array([self.e1, self.e2, self.n])
        if np.linalg.det(basis) <= 0 or not np.allclose(
            basis @ basis.T, np.eye(3), atol=1e-10, rtol=0
        ):
            raise ValueError("Expected a right-handed orthonormal frame.")
        return self


class StrainConventionSchema(_SchemaModel):
    membrane_order: tuple[Literal["e11"], Literal["e22"], Literal["g12"]]
    bending_order: tuple[Literal["k11"], Literal["k22"], Literal["k12"]]
    shear_order: tuple[Literal["g13"], Literal["g23"]]
    engineering_shear: Literal[True]
    reference_surface: str
    normal_positive: Literal["+n"]


class ValidityReportSchema(_SchemaModel):
    """Serialized tangent-plane validity ratios and warning codes."""

    h_over_R: float | None = Field(default=None, allow_inf_nan=False)
    p_over_R: float | None = Field(default=None, allow_inf_nan=False)
    p_over_L_response: float | None = Field(default=None, allow_inf_nan=False)
    coupling_ratios: dict[str, float]
    warnings: tuple[str, ...]

    @field_validator("h_over_R", "p_over_R", "p_over_L_response", mode="before")
    @classmethod
    def _validate_optional_float(cls, value: Any) -> float | None:
        if value is None:
            return None
        return _finite_float(value, path="validity ratio")

    @field_validator("coupling_ratios", mode="before")
    @classmethod
    def _validate_coupling_ratios(cls, value: Any) -> dict[str, float]:
        if not isinstance(value, Mapping):
            msg = "coupling_ratios must be a mapping."
            raise ValueError(msg)
        return {
            str(key): _finite_float(item, path=f"coupling_ratios.{key}")
            for key, item in value.items()
        }


class ABDStiffnessSchema(_SchemaModel):
    """Serialized linear ABD stiffness using Tensyl's canonical C8 tangent."""

    tangent_c8: list[list[float]]
    frame: FrameSchema
    strain_convention: StrainConventionSchema
    areal_mass: float | None = Field(default=None, allow_inf_nan=False)
    metadata: dict[str, PlainYaml]
    validity: ValidityReportSchema | None

    @field_validator("tangent_c8", mode="before")
    @classmethod
    def _validate_tangent(cls, value: Any) -> list[list[float]]:
        return _finite_matrix(value, shape=(8, 8), path="C8")

    @field_validator("areal_mass", mode="before")
    @classmethod
    def _validate_optional_areal_mass(cls, value: Any) -> float | None:
        if value is None:
            return None
        return _finite_float(value, path="areal_mass")

    @field_validator("metadata", mode="before")
    @classmethod
    def _validate_metadata(cls, value: Any) -> dict[str, PlainYaml]:
        checked = _plain_yaml_mapping(value, path="metadata")
        return {} if checked is None else checked

    def build(self) -> Section:
        c = np.array(self.tangent_c8)
        if not np.allclose(c, c.T, rtol=1e-12, atol=0) or c[:6, 6:].any():
            raise ValueError("C8 must be symmetric with no shear coupling to ABD.")
        shear = np.diag(c)[6:]
        # A coupled shear law cannot be represented by two independent values.
        if c[6, 7] or min(shear) <= 0:
            shear = None
        return Section(c[:6, :6], shear=shear, areal_mass=self.areal_mass)


type HomogenizationSource = Literal["energy", "direct_ec", "rve", "imported"]


class HomogenizationResultSchema(_SchemaModel):
    """Serialized homogenization result plus attached validity and diagnostics."""

    stiffness: ABDStiffnessSchema
    validity: ValidityReportSchema
    diagnostics: dict[str, PlainYaml]
    assumptions: tuple[str, ...]
    source: HomogenizationSource

    @field_validator("diagnostics", mode="before")
    @classmethod
    def _validate_diagnostics(cls, value: Any) -> dict[str, PlainYaml]:
        checked = _plain_yaml_mapping(value, path="diagnostics")
        return {} if checked is None else checked

    @model_validator(mode="after")
    def _validate_stiffness_validity(self) -> HomogenizationResultSchema:
        if self.stiffness.validity is not None and self.stiffness.validity != self.validity:
            # Result validity is duplicated intentionally so downstream tools
            # can read either the result envelope or the stiffness payload. They
            # must agree when both are present.
            msg = "homogenization_result stiffness validity does not match result validity."
            raise ValueError(msg)
        return self


class ExternalWorkflowEnvelope(_SchemaModel):
    schema_name: Literal["tensyl.external_workflow"]
    schema_version: Literal[2, 3, 4]
    artifact_type: str
    producer: ProducerSchema
    units: dict[str, PlainYaml] | None = None
    payload: dict[str, Any]

    @field_validator("units", mode="before")
    @classmethod
    def check_units(cls, value):
        return _plain_yaml_mapping(value, path="units")

    def build(self) -> Section:
        kind = self.artifact_type
        if self.schema_version < 4:
            if kind == "abd_stiffness":
                return ABDStiffnessSchema.model_validate(self.payload).build()
            if kind == "homogenization_result":
                return HomogenizationResultSchema.model_validate(self.payload).stiffness.build()
            if kind in ("canonical_unit_cell", "abd_atlas"):
                raise SchemaError("Open this file with Tensyl 0.4 and export its stiffness.")
            if kind == "thermal_resultants":
                raise SchemaError(
                    "Open this file with Tensyl 0.4 and supply thermal loads per degree."
                )
        elif kind == "section":
            return SectionInput.model_validate(self.payload).build()
        elif kind == "wall":
            fields = self.payload.copy()
            data = fields.pop("materials", None)
            if not isinstance(data, dict):
                raise SchemaError("Supply the materials for the wall.")
            materials = {}
            for key, props in data.items():
                if not isinstance(key, str) or not isinstance(props, dict):
                    raise SchemaError("Each named material requires a mapping.")
                material = OrthotropicPlyMaterial if "E1" in props else IsotropicMaterial
                values: dict[str, Any] = {
                    k: None if v is None else _finite_float(v, path=k) for k, v in props.items()
                }
                materials[key] = material(**values)
            return DrawingInput.model_validate(fields).build(materials)
        raise SchemaError(f"Unsupported artifact_type {kind!r} for version {self.schema_version}.")


def to_schema(obj: WorkflowObject, *, units: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Write a scalar wall or supplied section. The units describe the numbers as given."""
    if not isinstance(obj, Section):
        raise SchemaError("Supply a Wall or Section.")
    try:
        materials = {}
        data = record(obj, materials)
        kind = "section"
        if isinstance(obj, Wall):
            kind = "wall"
            data["materials"] = materials
        return ExternalWorkflowEnvelope(
            schema_name=SCHEMA_NAME,
            schema_version=SCHEMA_VERSION,
            artifact_type=kind,
            producer=ProducerSchema.from_tensyl(),
            units=_plain_yaml_mapping(units, path="units"),
            payload=data,
        ).model_dump(mode="json")
    except (TypeError, ValueError) as exc:
        raise SchemaError(str(exc)) from exc


def from_schema(payload: Mapping[str, Any]) -> WorkflowObject:
    """Read a drawing, section or an earlier stiffness in its original local axes."""
    try:
        return ExternalWorkflowEnvelope.model_validate(payload).build()
    except ValidationError as exc:
        raise _validation_error(exc) from exc
    except (TypeError, ValueError) as exc:
        raise SchemaError(str(exc)) from exc


def to_yaml(
    obj: WorkflowObject,
    *,
    units: Mapping[str, Any] | None = None,
) -> str:
    """Serialize an object to a safe YAML string.

    Args:
        obj: A scalar wall or section.
        units: Optional plain mapping describing the unit system.

    Returns:
        Safe-YAML text containing the versioned schema payload.

    Raises:
        SchemaError: If the object cannot be represented by the schema.
    """

    return yaml.safe_dump(to_schema(obj, units=units), sort_keys=False)


def to_json(
    obj: WorkflowObject,
    *,
    units: Mapping[str, Any] | None = None,
) -> str:
    """Serialize an object to deterministic JSON text.

    Args:
        obj: A scalar wall or section.
        units: Optional plain mapping describing the unit system.

    Returns:
        Pretty-printed JSON text with a trailing newline.

    Raises:
        SchemaError: If the object cannot be represented by the schema or would
            require non-finite JSON constants.
    """

    try:
        return json.dumps(to_schema(obj, units=units), indent=2, allow_nan=False) + "\n"
    except ValueError as exc:
        raise SchemaError(str(exc)) from exc


def from_yaml(text: str) -> WorkflowObject:
    """Load a Tensyl object from a safe YAML string.

    Args:
        text: YAML text containing a versioned external-workflow mapping.

    Returns:
        A wall or supplied section.

    Raises:
        SchemaError: If the YAML is invalid, unsafe, not a mapping, or fails
            schema validation.
    """

    try:
        # safe_load rejects executable YAML tags; schema validation then checks
        # the resulting plain data structure.
        payload = yaml.safe_load(text)
    except yaml.YAMLError as exc:
        msg = "invalid YAML payload."
        raise SchemaError(msg) from exc
    if not isinstance(payload, Mapping):
        msg = "YAML root must be a mapping."
        raise SchemaError(msg)
    return from_schema(payload)


def _reject_json_constant(value: str) -> None:
    # json.loads accepts NaN/Infinity by default. External artifacts should not.
    msg = f"invalid JSON constant {value!r}."
    raise ValueError(msg)


def from_json(text: str) -> WorkflowObject:
    """Load a Tensyl object from a JSON string.

    Args:
        text: JSON text containing a versioned external-workflow mapping.

    Returns:
        A wall or supplied section.

    Raises:
        SchemaError: If the JSON is invalid, contains NaN or infinity, is not a
            mapping, or fails schema validation.
    """

    try:
        payload = json.loads(text, parse_constant=_reject_json_constant)
    except (json.JSONDecodeError, ValueError) as exc:
        msg = "invalid JSON payload."
        raise SchemaError(msg) from exc
    if not isinstance(payload, Mapping):
        msg = "JSON root must be a mapping."
        raise SchemaError(msg)
    return from_schema(payload)


def write_yaml(
    obj: WorkflowObject,
    path: str | PathLike[str],
    *,
    units: Mapping[str, Any] | None = None,
) -> None:
    """Write an object to a safe YAML file.

    Args:
        obj: A scalar wall or section.
        path: Destination file path.
        units: Optional plain mapping describing the unit system.

    Raises:
        SchemaError: If the object cannot be represented by the schema.
        OSError: If the file cannot be written.
    """

    Path(path).write_text(to_yaml(obj, units=units), encoding="utf-8")


def write_json(
    obj: WorkflowObject,
    path: str | PathLike[str],
    *,
    units: Mapping[str, Any] | None = None,
) -> None:
    """Write an object to a JSON file.

    Args:
        obj: A scalar wall or section.
        path: Destination file path.
        units: Optional plain mapping describing the unit system.

    Raises:
        SchemaError: If the object cannot be represented by the schema.
        OSError: If the file cannot be written.
    """

    Path(path).write_text(to_json(obj, units=units), encoding="utf-8")


def read_yaml(path: str | PathLike[str]) -> WorkflowObject:
    """Read a Tensyl object from a safe YAML file.

    Args:
        path: Source YAML file path.

    Returns:
        A wall or supplied section.

    Raises:
        SchemaError: If the file contents fail YAML or schema validation.
        OSError: If the file cannot be read.
    """

    return from_yaml(Path(path).read_text(encoding="utf-8"))


def read_json(path: str | PathLike[str]) -> WorkflowObject:
    """Read a Tensyl object from a JSON file.

    Args:
        path: Source JSON file path.

    Returns:
        A wall or supplied section.

    Raises:
        SchemaError: If the file contents fail JSON or schema validation.
        OSError: If the file cannot be read.
    """

    return from_json(Path(path).read_text(encoding="utf-8"))


__all__ = [
    "SCHEMA_NAME",
    "SCHEMA_VERSION",
    "SchemaError",
    "from_json",
    "from_schema",
    "from_yaml",
    "read_json",
    "read_yaml",
    "to_json",
    "to_schema",
    "to_yaml",
    "write_json",
    "write_yaml",
]
