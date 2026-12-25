"""Versioned, declarative input for a Tensyl study. No execution or file references."""

from __future__ import annotations

import json
import re
from collections.abc import Mapping
from dataclasses import MISSING, fields
from pathlib import Path
from typing import Annotated, Any, Literal, Self, get_type_hints

import yaml
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    PositiveFloat,
    PositiveInt,
    create_model,
    model_validator,
)

import tensyl as ts
from tensyl.io.schema import ABDStiffnessSchema, CanonicalUnitCellSchema
from tensyl.shells.results.probe import _QUANTITIES

type Name = Annotated[str, Field(min_length=1, pattern=r"\S")]
type Ratio = Annotated[float, Field(gt=0, lt=1)]
type Triple = Annotated[list[float], Field(min_length=3, max_length=3)]
type Place = Literal["start", "end"] | Annotated[list[Name], Field(min_length=2, max_length=2)]
type Orders = Annotated[list[Annotated[int, Field(ge=0)]], Field(min_length=1)] | Through


class _Spec(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, strict=True)


def _record(name, domain, *, omit=(), kind=None, base=_Spec, **constraints):
    """Derive input fields and defaults from the drawing, overriding file representations.

    References use names, arrays are lists, and dimensions can require tighter
    bounds than a float annotation describes. Ignore computed and private data.
    """
    annotations = get_type_hints(domain)
    definitions: dict[str, Any] = {}
    for field in fields(domain):
        key = field.name
        if not field.init or key.startswith("_") or key in omit:
            continue
        default = field.default
        if field.default_factory is not MISSING:
            default = Field(default_factory=field.default_factory)
        elif default is MISSING:
            default = ...
        elif isinstance(default, tuple):
            default = list(default)
        definitions[key] = (constraints.pop(key, annotations[key]), default)
    if constraints:
        raise TypeError(f"{name} has constraints for unknown fields {tuple(constraints)}")
    if kind is not None:
        definitions["kind"] = (kind, ...)
    return create_model(name, __base__=base, **definitions)


Metal = _record(
    "Metal",
    ts.IsotropicMaterial,
    E=PositiveFloat,
    nu=Annotated[float, Field(gt=-1, lt=0.5)],
    density=Annotated[float, Field(ge=0)] | None,
)
Blades = _record("Blades", ts.Ribs, width=PositiveFloat, pitch=PositiveFloat)
Scales = _record(
    "Scales",
    ts.ValidityContext,
    characteristic_height=PositiveFloat | None,
    pitch=PositiveFloat | None,
    min_radius=PositiveFloat | Literal["flat"] | None,
    response_length=PositiveFloat | None,
)


class WallInput(_Spec):
    context: Scales | None = None


Sheet = _record(
    "Sheet",
    ts.Skin,
    base=WallInput,
    kind=Literal["skin"],
    material=Name,
    thickness=PositiveFloat,
)
Grid = _record(
    "Grid",
    ts.Orthogrid,
    base=WallInput,
    kind=Literal["orthogrid"],
    material=Name,
    skin_thickness=PositiveFloat,
    total_height=PositiveFloat,
    stringers=Blades,
    rings=Blades,
)
Lamina = _record(
    "Lamina",
    ts.OrthotropicPlyMaterial,
    E1=PositiveFloat,
    E2=PositiveFloat,
    G12=PositiveFloat,
    G13=PositiveFloat,
    G23=PositiveFloat,
    density=Annotated[float, Field(ge=0)] | None,
)


class Layer(_Spec):
    material: Metal | Lamina
    thickness: PositiveFloat
    inward: float
    angle: float = 0.0
    label: str = ""


Profile = _record("Profile", ts.BeamProfile, area=PositiveFloat, Iy=PositiveFloat)


class Expansion(_Spec):
    N_T: Triple
    M_T: Triple


class _Recoverable(WallInput):
    layers: list[Layer] = Field(default_factory=list)
    profiles: list[Profile | None] = Field(default_factory=list)
    thermal: Expansion | None = None


class Section(_Recoverable):
    """Mechanical data in study units, with optional nominal stress recovery."""

    kind: Literal["section"]
    data: CanonicalUnitCellSchema | ABDStiffnessSchema


class Import(_Recoverable):
    """Older studies contain a separate versioned external workflow envelope."""

    kind: Literal["artifact"]
    data: dict[str, Any]


type Wall = Annotated[Sheet | Grid | Section | Import, Field(discriminator="kind")]


Cylinder = _record(
    "Cylinder",
    ts.Cylinder,
    kind=Literal["cylinder"],
    omit=("label",),
    radius=PositiveFloat,
    length=PositiveFloat,
)
Head = _record(
    "Head",
    ts.EllipsoidalHead,
    kind=Literal["head"],
    radius=PositiveFloat,
    depth=PositiveFloat,
    cut_radius=Annotated[float, Field(ge=0)],
)
Cone = _record(
    "Cone",
    ts.ConicalFrustum,
    kind=Literal["cone"],
    omit=("label",),
    radius_start=PositiveFloat,
    radius_end=PositiveFloat,
    length=PositiveFloat,
)
Sphere = _record("Sphere", ts.Sphere, kind=Literal["sphere"], omit=("label",), radius=PositiveFloat)


class Cap(_Spec):
    kind: Literal["cap"]
    radius: PositiveFloat
    half_angle: PositiveFloat


Arc = _record(
    "Arc",
    ts.CircularArc,
    kind=Literal["arc"],
    radius_start=PositiveFloat,
    radius=PositiveFloat,
)


class Land(_Spec):
    """A full replacement wall. Supply a physical arc width or a fixed included angle."""

    wall: Name
    start: float = 0.0
    end: float = 1.0
    count: PositiveInt = 1
    width: PositiveFloat | None = None
    span: PositiveFloat | None = None
    angle: float = 0.0
    quadrature: Annotated[int, Field(ge=0)] = 0


class Part(_Spec):
    name: Name
    surface: Annotated[Cylinder | Head | Cone | Sphere | Cap | Arc, Field(discriminator="kind")]
    wall: Name
    regions: dict[Name, Land] = Field(default_factory=dict)
    elements: PositiveInt = 32
    cluster: Literal["start", "end", "both"] | None = None


Restraint = _record("Restraint", ts.Edge)


class Support(_Spec):
    """At an open end or a pair of adjacent part names in increasing x order."""

    at: Place
    edge: Literal["free", "clamped"] | Restraint


Bending = _record("Bending", ts.BendingMoment, kind=Literal["moment"], at=Place)
Lateral = _record("Lateral", ts.LateralForce, kind=Literal["lateral"], at=Place)
Torque = _record("Torque", ts.Torque, kind=Literal["torque"], at=Place)
Pattern = _record(
    "Pattern",
    ts.Pattern,
    count=PositiveInt,
    width=PositiveFloat | None,
    span=PositiveFloat | None,
)
Ring = _record(
    "Ring",
    ts.RingLoad,
    kind=Literal["ring"],
    at=Place,
    order=Annotated[int, Field(ge=0)],
    pattern=Pattern | None,
    cosine=Triple,
    sine=Triple,
)


type Action = Annotated[Bending | Lateral | Torque | Ring, Field(discriminator="kind")]


# v1 keys each case by name. Ring actions and pressure boundaries use
# different representations on a chain and on a drawing with cavities.
Case = _record(
    "Case",
    ts.Case,
    loads=list[Action],
    omit=(
        "name",
        "cavities",
        "walls",
        "ends",
        "acceleration",
        "ambient_pressure",
        "dry_inertia",
        "masses",
        "increments",
        "fill_control",
    ),
)


class _Reading(_Spec):
    part: Name
    quantity: str = Field(json_schema_extra={"enum": list(_QUANTITIES)})
    region: Name | None = None
    member: Name | Annotated[int, Field(ge=0)] | None = None
    fiber: Literal["inward", "outward", "centroid"] | None = None


class Target(_Reading):
    """Read one fixed location."""

    u: Annotated[float, Field(ge=0, le=1)]
    theta: float = 0.0
    side: Literal["left", "right"] = "right"


class Extremum(_Reading):
    """Search both element limits, retaining the signed governing sample."""

    criterion: Literal["min", "max", "magnitude"]
    samples_per_element: Annotated[int, Field(ge=3)] = 4
    angles: PositiveInt | None = None


class Through(_Spec):
    """Include every order from zero through this value, inclusive."""

    through: Annotated[int, Field(ge=0)]


class Harmonics(_Spec):
    """Retained equilibrium orders. Include zero and at least one other order."""

    orders: Orders
    angles: PositiveInt | None = None
    enrichment: Literal["auto", "off", "fixed"] = "off"


Accuracy = _record(
    "Accuracy",
    ts.Accuracy,
    enrichment=Literal["auto", "off", "fixed"],
    max_order=PositiveInt,
    max_pairs=PositiveInt,
    min_pairs=PositiveInt,
    guard=PositiveInt,
    output=Ratio,
    force=Ratio,
    motion=Ratio,
    work=Ratio,
    stability=Ratio,
)


class AutomaticJob(_Spec):
    accuracy: Accuracy | None = None

    @property
    def controls(self):
        return ts.Accuracy(**self.accuracy.model_dump()) if self.accuracy is not None else None


class Solve(AutomaticJob):
    absolute: dict[Name, Annotated[float, Field(ge=0)]] = Field(default_factory=dict)
    solver: Literal["direct", "krylov"] = "direct"
    kind: Literal["solve"]
    cyclic: bool = False
    case: Name
    geometry: Literal["linear", "nonlinear"] = "nonlinear"
    steps: PositiveInt = 1
    tolerance: Ratio = 1.0e-8
    stability: Orders | None = None
    linear_buckling: Orders | None = None
    check_orders: Orders | None = None
    equilibrium_tolerance: Ratio = 1.0e-5
    pickup: dict[
        Name, Annotated[list[Annotated[float, Field(ge=0, le=1)]], Field(min_length=1)]
    ] = Field(default_factory=dict)
    strength: bool = False
    samples_per_element: Annotated[int, Field(ge=3)] = 4
    angles: PositiveInt | None = None
    wrt: list[Name] | None = None


class Buckling(AutomaticJob):
    solver: Literal["direct", "krylov"] = "direct"
    kind: Literal["buckling"]
    relative_gap: PositiveFloat | None = None
    cyclic: bool = False
    increment: Name
    preload: Name | None = None
    orders: Orders | None = None
    max_factor: PositiveFloat = 1.0
    required_factor: PositiveFloat | None = None
    intervals: PositiveInt = 8
    rtol: Annotated[float, Field(ge=1.0e-10, lt=1)] = 1.0e-4
    tolerance: Ratio = 1.0e-10
    wrt: list[Name] | None = None
    mode_shapes: bool = False
    angles: PositiveInt | None = None
    equilibrium_tolerance: Ratio = 1.0e-5


class Trace(AutomaticJob):
    """Follow a path through turns. Supply orders to test its first sampled loss."""

    kind: Literal["trace"]
    cyclic: bool = False
    increment: Name
    preload: Name | None = None
    step: PositiveFloat = 0.05
    steps: PositiveInt = 40
    min_step: PositiveFloat | None = None
    displacement_scale: PositiveFloat | None = None
    tolerance: Ratio = 1.0e-8
    max_iterations: PositiveInt = 16
    stop_after_turns: PositiveInt | None = None
    orders: Orders | None = None
    angles: PositiveInt | None = None
    rtol: Annotated[float, Field(ge=1.0e-10, lt=1)] = 1.0e-4
    equilibrium_tolerance: Ratio = 1.0e-5
    mode_shapes: bool = False


class Sweep(AutomaticJob):
    """Pairs broadcast by default. A product varies the last axis fastest."""

    kind: Literal["sweep"]
    cases: Annotated[list[Name], Field(min_length=1)]
    dimensions: Annotated[
        dict[Name, Annotated[list[float], Field(min_length=1)]], Field(min_length=1)
    ]
    layout: Literal["paired", "product"] = "paired"
    size: PositiveInt = 32
    steps: PositiveInt = 1
    tolerance: Ratio = 1.0e-8
    stability: Orders | None = None
    candidates: list[Annotated[int, Field(ge=0)]] | None = None


class ArcLaw(_Spec):
    pattern: Pattern | None = None
    axial: Literal["rigid", "free"] | float = "rigid"
    radial: Literal["rigid", "free"] | float = "rigid"
    circumferential: Literal["rigid", "free"] | float = "rigid"
    rotation: Literal["rigid", "free"] | float = "rigid"
    matrix: list[list[float]] | None = None


class Interface(ArcLaw):
    arcs: dict[Name, ArcLaw] = Field(default_factory=dict)


class Junction(_Spec):
    ends: list[Name]
    radius: PositiveFloat | None = None
    attachments: dict[Name, Interface] = Field(default_factory=dict)


class Cavity(_Spec):
    parts: list[Name]
    seals: list[Name] = Field(default_factory=list)


Samples = _record("Samples", ts.Profile, stations=list[float], values=list[float])
Face = _record("Face", ts.Pressure, head=float | Samples | None, profile=Samples | None)
Inventory = _record("Inventory", ts.Fill, density=PositiveFloat)
RingAction = _record(
    "RingAction",
    ts.Action,
    at=Name,
    pattern=Pattern | None,
    order=Annotated[int, Field(ge=0)],
)


type Ends = dict[Name, Literal["wall_only", "closed"]]
type Mounts = dict[Name, Literal["clamped", "free"] | Restraint | Interface]


StageCase = _record(
    "StageCase",
    ts.Case,
    omit=("name", "pressure", "pressure_gradient", "caps", "axial_force", "extension"),
    cavities=dict[Name, float | Face | Inventory],
    walls=dict[Name, float | Face | Samples],
    ends=Ends,
    masses=dict[Name, float],
    increments=dict[Name, float],
    loads=list[RingAction],
)


class Stage(_Spec):
    enrichment: Literal["auto", "off", "fixed"] = "off"
    rings: dict[Name, Junction]
    cavities: dict[Name, Cavity] = Field(default_factory=dict)
    supports: Mounts
    orders: Orders = Field(default_factory=lambda: [0])
    cases: dict[Name, StageCase] = Field(default_factory=dict)


Differential = _record(
    "Differential",
    ts.DeltaPressure,
    target=Name | list[Name],
    reaction=Name | list[Name] | None,
    balance_at=Name | None,
    ends=Ends,
)


class Service(AutomaticJob):
    absolute: dict[Name, Annotated[float, Field(ge=0)]] = Field(default_factory=dict)
    wrt: list[Name] | None = None
    kind: Literal["service"]
    case: Name
    steps: PositiveInt = 1
    angles: list[float] = Field(default_factory=lambda: [0.0])
    strength: bool = True


class Capability(AutomaticJob):
    kind: Literal["capability"]
    required: float | None = None
    test: Differential | RingAction
    parts: list[Name] | None = None
    supports: Mounts | None = None
    extract: bool = False
    preload: Name | None = None
    orders: Orders | None = None
    steps: PositiveInt = 8
    method: Literal["linear", "nonlinear"] = "nonlinear"
    tolerance: Ratio = 1e-5
    continuation: Annotated[int, Field(ge=0)] = 0
    shape: bool = False


type Job = Annotated[
    Solve | Buckling | Trace | Sweep | Service | Capability, Field(discriminator="kind")
]


class Study(_Spec):
    """One named study in consistent units. All angles are in radians.

    SI uses metres, newtons, kilograms and temperature differences in K.
    The in-lbf system uses inches, lbf, lbm and temperature differences
    in degrees Fahrenheit. No implicit conversion takes place.
    """

    format: Literal["tensyl.study/v1"]
    stage: Stage | None = None
    id: Name
    units: Literal["SI", "in-lbf"]
    materials: dict[Name, Metal] = Field(default_factory=dict)
    walls: Annotated[dict[Name, Wall], Field(min_length=1)]
    parts: list[Part] = Field(default_factory=list)
    pressure_offset: float = 0.0
    supports: list[Support] = Field(default_factory=list)
    quadrature: Annotated[int, Field(ge=4, le=16)] = 5
    harmonics: Harmonics | None = None
    cases: dict[Name, Case] = Field(default_factory=dict)
    probes: dict[Name, Target | Extremum] = Field(default_factory=dict)
    jobs: dict[Name, Job] = Field(default_factory=dict)

    def yaml(self) -> str:
        """Editable study input with defaults omitted. Keeps SI or in-lbf unchanged."""
        return yaml.dump(
            Dumper=_Dumper,
            data=self.model_dump(mode="json", exclude_defaults=True),
            sort_keys=False,
            allow_unicode=True,
        )

    @model_validator(mode="after")
    def _structure(self) -> Self:
        if self.stage is not None and (
            not self.parts or self.cases or self.harmonics or self.pressure_offset or self.supports
        ):
            raise ValueError("Use stage.cases, stage.orders and stage.supports with stage parts.")
        if any(
            (self.stage is not None) != isinstance(j, (Service, Capability))
            for j in self.jobs.values()
        ):
            raise ValueError("Choose service or capability jobs only with a stage.")
        if not self.parts and (
            self.jobs
            or self.harmonics
            or self.cases
            or self.probes
            or self.supports
            or self.pressure_offset
        ):
            raise ValueError("Add parts for a shell calculation, or keep only materials and walls.")
        if len({p.name for p in self.parts}) != len(self.parts):
            raise ValueError("Each part needs a unique name.")
        return self


def _unique(items):
    result = {}
    for key, value in items:
        if not isinstance(key, str):
            raise ValueError("Study keys must be strings.")
        if key in result:
            raise ValueError(f"Duplicate key {key!r}.")
        result[key] = value
    return result


class _Loader(yaml.SafeLoader):
    """Fail on duplicate keys, merge keys and alias references in study files."""

    def construct_mapping(self, node, deep=False):
        return _unique(self.construct_pairs(node, deep=deep))

    def compose_node(self, parent, index):
        if self.check_event(yaml.events.AliasEvent):
            raise ValueError("YAML aliases are unsupported. Reference materials and walls by name.")
        return super().compose_node(parent, index)


# PyYAML's implicit float tag otherwise misses 70e9 and JSON's 1.2e7.
_Loader.add_implicit_resolver(
    "tag:yaml.org,2002:float",
    re.compile(r"^[-+]?[0-9]+(?:\.[0-9]*)?[eE][-+]?[0-9]+$"),
    list("-+0123456789"),
)


class _Dumper(yaml.SafeDumper):
    """Quote names that our loader would otherwise read as exponents."""

    yaml_implicit_resolvers = _Loader.yaml_implicit_resolvers


def _payload(data, syntax):
    if isinstance(data, Mapping):
        return data
    if syntax == "json":
        payload = json.loads(data, object_pairs_hook=_unique)
    elif syntax == "yaml":
        payload = yaml.load(data, Loader=_Loader)
    else:
        raise ValueError("Choose syntax='json' or 'yaml'.")
    return payload


def parse(data: str | Mapping, *, syntax: Literal["yaml", "json"] = "yaml") -> Study:
    """Parse a legacy input without changing its original force measures."""
    return Study.model_validate(_payload(data, syntax))


def read(path: str | Path) -> Study:
    """Read one local .json, .yaml or .yml study. Never follows model references."""
    p = Path(path)
    if p.suffix.lower() not in (".json", ".yaml", ".yml"):
        raise ValueError("Use a .json, .yaml or .yml file.")
    return parse(
        p.read_text(encoding="utf-8"), syntax="json" if p.suffix.lower() == ".json" else "yaml"
    )
