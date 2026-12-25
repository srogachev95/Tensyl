"""The editable, unit-specific drawing. Keep geometry relationships in the input."""

from __future__ import annotations

from typing import Annotated, Literal

import yaml
from pydantic import Field, NonNegativeFloat, PositiveFloat, PositiveInt, model_validator

from tensyl.study.schema import Arc, Cap, Cone, Cylinder, Head, Name, Sphere, _Dumper, _Spec

type Point = Annotated[list[float], Field(min_length=2, max_length=2)]
type Vector = Annotated[list[float], Field(min_length=4, max_length=4)]
type Value = float | Annotated[list[Point], Field(min_length=2)]
type Position = Name | float


class CubicInput(_Spec):
    kind: Literal["cubic"]
    points: list[Point]


class Material(_Spec):
    kind: Literal["metal", "ply"] = "metal"
    properties: dict[Name, Value]
    limits: dict[Name, Value] = {}
    expansion: Literal["instantaneous", "total"] = "instantaneous"
    conductivity: Value | None = None
    transverse_conductivity: Value | None = None

    @model_validator(mode="after")
    def data(self):
        required = (
            {"E", "nu"} if self.kind == "metal" else {"E1", "E2", "G12", "G13", "G23", "nu12"}
        )
        expansion = {"alpha"} if self.kind == "metal" else {"alpha1", "alpha2"}
        keys = self.properties.keys()
        if not required <= keys or keys - required - expansion - {"density"}:
            raise ValueError(f"Check the {self.kind} properties. Required {sorted(required)}.")
        if bool(keys & expansion) and not expansion <= keys:
            raise ValueError("Supply expansion in both ply axes.")
        if self.expansion == "total" and any(
            not isinstance(self.properties[k], list) for k in keys & expansion
        ):
            raise ValueError("Total expansion requires an extension table.")
        if self.transverse_conductivity is not None and self.conductivity is None:
            raise ValueError("Specify both conductivity directions.")
        for v in (
            *self.properties.values(),
            *self.limits.values(),
            self.conductivity,
            self.transverse_conductivity,
        ):
            if isinstance(v, list) and (
                v[0][0] <= 0 or any(a[0] >= b[0] for a, b in zip(v[:-1], v[1:], strict=True))
            ):
                raise ValueError("Use strictly increasing absolute temperatures.")
        return self


class Layer(_Spec):
    material: Name
    thickness: PositiveFloat
    angle: float = 0.0


class Wall(_Spec):
    kind: Literal["skin", "orthogrid", "laminate"]
    material: Name | None = None
    layers: list[Layer] = []
    dimensions: dict[Name, Value] = {}
    stringer_count: PositiveInt | None = None
    side: Literal["inward", "outward"] = "inward"


class Station(_Spec):
    kind: Literal["x", "fraction", "u", "distance"] = "distance"
    relative_to: Name | None = None
    value: float


class Sector(_Spec):
    angle: float = 0.0
    span: Annotated[float, Field(gt=0, le=6.283185307179586)] = 6.283185307179586
    count: PositiveInt = 1

    @model_validator(mode="after")
    def spacing(self):
        if self.count * self.span > 6.283185307179586 + 1e-14 and getattr(
            self, "kind", None
        ) not in ("circle", "curve"):
            raise ValueError("Adjacent intervals overlap.")
        return self


class Band(Sector):
    start: Position = "start"
    end: Position = "end"
    wall: Name


class Opening(Sector):
    kind: Literal["window", "circle", "rounded", "curve"]
    start: Position | None = None
    end: Position | None = None
    center: Position | None = None
    radius: PositiveFloat | None = None
    points: list[Point] = []
    divisions: Annotated[int, Field(ge=4)] = 12

    @model_validator(mode="after")
    def shape(self):
        if self.kind in ("circle", "curve") and (
            self.start is not None or self.end is not None or self.span != 6.283185307179586
        ):
            raise ValueError("Place the loop by center and angle.")
        if self.kind in ("window", "rounded") and (
            self.center is not None or self.span >= 6.283185307179586
        ):
            raise ValueError("Use two stations and a window span below one turn.")
        if bool(self.points) != (self.kind == "curve") or (self.radius is not None) != (
            self.kind in ("rounded", "circle")
        ):
            raise ValueError("Check the opening radius or curve control points.")
        return self


class Part(_Spec):
    surface: Annotated[
        Cylinder | Head | Sphere | Cone | Cap | Arc | CubicInput, Field(discriminator="kind")
    ]
    wall: Name
    elements: PositiveInt = 6
    features: dict[Name, Station] = {}
    bands: dict[Name, Band] = {}
    openings: dict[Name, Opening] = {}


class Joint(Sector):
    kind: Literal["tied", "elastic", "free"] = "tied"
    stiffness: Vector | list[Vector] | None = None

    @model_validator(mode="after")
    def law(self):
        if (self.kind == "elastic") != (self.stiffness is not None):
            raise ValueError("Only elastic arcs take a stiffness.")
        if self.stiffness is not None:
            import numpy as np

            from tensyl.shells.drawing.topology import Attachment

            a = np.asarray(self.stiffness)
            Attachment(matrix=np.diag(a) if a.ndim == 1 else a)
        return self


class Contact(Sector):
    conductance: NonNegativeFloat | Literal["perfect"]


class Ring(_Spec):
    sides: Annotated[list[Name], Field(min_length=2)]
    radius: PositiveFloat | None = None
    smooth: bool = False
    attachments: dict[Name, dict[Name, Joint]] = {}


class HeatJoint(_Spec):
    sides: Annotated[list[Name], Field(min_length=2, max_length=2)]
    arcs: dict[Name, Contact]


class Temperature(Sector):
    part: Name
    start: Position = "start"
    end: Position = "end"
    unit: Literal["K", "degC", "delta_K"] = "K"
    value: Value | None = None
    xyzt: list[Vector] = []
    tolerance: PositiveFloat = 1e-6
    frame: Literal["assembly", "part"] = "assembly"
    datum: Literal["reference"] = "reference"

    @model_validator(mode="after")
    def source(self):
        if (self.value is None) == (not self.xyzt):
            raise ValueError("Supply a profile or XYZ temperatures.")
        return self


class Thermal(_Spec):
    boundaries: dict[Name, Temperature]
    conduct: bool = False


class Force(Sector):
    at: Name
    components: Vector
    measure: Literal["total", "per_length", "per_radian"]
    order: Annotated[int, Field(ge=0)] = 0
    phase: float = 0.0


class SurfaceLoad(_Spec):
    """Dead traction normal to the drawing or acceleration of the wall mass."""

    part: Name
    kind: Literal["normal_pressure", "axial_acceleration"]
    value: float


class Case(_Spec):
    parent: Name | None = None
    actions: dict[Name, float] = {}
    pressures: dict[Name, float] = {}
    temperature: Name | None = None
    steps: PositiveInt = 1
    geometry: Literal["linear", "nonlinear"] = "nonlinear"
    stability: bool = False
    buckling: bool = False
    subdivisions: Annotated[int, Field(ge=0, le=12)] = 4


class Drawing(_Spec):
    format: Literal["tensyl.study/v2"]
    units: Literal["SI"]
    id: Name
    reference_temperature: PositiveFloat = 293.15
    materials: dict[Name, Material]
    walls: dict[Name, Wall]
    parts: dict[Name, Part]
    rings: dict[Name, Ring] = {}
    cavities: dict[Name, list[Name]] = {}
    supports: dict[Name, Literal["clamped", "fixed", "free"]] = {}
    thermal_joints: dict[Name, HeatJoint] = {}
    temperatures: dict[Name, Thermal] = {}
    actions: dict[Name, Force] = {}
    surface_loads: dict[Name, SurfaceLoad] = {}
    probes: dict[Name, Name] = {}
    cases: dict[Name, Case] = {}
    angles: Annotated[int, Field(ge=4)] = 12
    edge_levels: Annotated[int, Field(ge=0, le=8)] = 0
    quadrature: Annotated[int, Field(ge=3, le=10)] = 4
    tolerance: Annotated[float, Field(gt=0, lt=1)] = 1e-8

    def yaml(self):
        return yaml.dump(
            self.model_dump(mode="json", exclude_defaults=True),
            Dumper=_Dumper,
            sort_keys=False,
            allow_unicode=True,
        )

    def prepare(self):
        from .model import Model

        return Model(Drawing.model_validate(self.model_dump()))
