"""One drawing for study files and solver-neutral wall records."""

from __future__ import annotations

from dataclasses import asdict
from math import pi
from typing import Annotated, Literal

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    NonNegativeFloat,
    PositiveFloat,
    PositiveInt,
    model_validator,
)

from tensyl.wall import Core, Grid, Rib, Section, Sheet, Wall

type Name = Annotated[str, Field(min_length=1, pattern=r"\S")]
type Point = Annotated[list[float], Field(min_length=2, max_length=2)]
type Table = Annotated[list[Point], Field(min_length=2)]
type Size = PositiveFloat | Table
type Pair = Annotated[list[float], Field(min_length=2, max_length=2)]
type Six = Annotated[list[float], Field(min_length=6, max_length=6)]


class _Input(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, strict=True)


class Blade(_Input):
    name: Name = "rib"
    width: Size
    pitch: Size | None = None
    count: PositiveInt | None = None
    angle: float = 0.0
    GJ: NonNegativeFloat | Table | None = None

    @model_validator(mode="after")
    def spacing(self):
        if (self.pitch is None) == (self.count is None):
            raise ValueError("Give either pitch or count for each rib.")
        if self.count and self.angle % pi != 0:
            raise ValueError("A rib count requires ribs along axis 1.")
        return self


class Web(_Input):
    kind: Literal["grid"]
    material: Name
    height: Size
    name: Name = "web"
    ribs: list[Blade] = Field(min_length=1)


class Ply(_Input):
    kind: Literal["sheet"]
    material: Name
    thickness: Size
    angle: float = 0.0
    name: Name = "skin"


class Spacer(_Input):
    kind: Literal["core"]
    thickness: Size
    G13: PositiveFloat
    G23: PositiveFloat
    density: NonNegativeFloat | None = None
    name: Name = "core"


class DrawingInput(_Input):
    layers: list[Annotated[Ply | Web | Spacer, Field(discriminator="kind")]] = Field(min_length=1)
    datum: Literal["skin", "inner", "middle", "outer"] = "skin"
    offset: float | Table = 0.0

    def dimensions(self, radius=None):
        yield self.offset
        for k in self.layers:
            if isinstance(k, Web):
                yield k.height
                for rib in k.ribs:
                    yield rib.width
                    if rib.count is not None:
                        if radius is None:
                            raise ValueError("Give pitch when the local radius is unknown.")
                        yield 2 * pi * radius / rib.count
                    else:
                        yield rib.pitch
                    if rib.GJ is not None:
                        yield rib.GJ
            else:
                yield k.thickness

    def build(self, materials, dimensions=None):
        values = iter(self.dimensions() if dimensions is None else dimensions)

        def size():
            v = next(values)
            if isinstance(v, list):
                raise ValueError("Use a stage drawing for a table along the part.")
            return v

        offset = size()
        layers = []
        for k in self.layers:
            h = size()
            if isinstance(k, Spacer):
                layers.append(Core(h, G13=k.G13, G23=k.G23, density=k.density, name=k.name))
                continue
            if k.material not in materials:
                raise ValueError(f"Unknown material {k.material!r}.")
            m = materials[k.material]
            if isinstance(k, Ply):
                layers.append(Sheet(h, m, angle=k.angle, name=k.name))
            else:
                ribs = [
                    Rib(
                        size(),
                        size(),
                        angle=r.angle,
                        name=r.name,
                        GJ=None if r.GJ is None else size(),
                    )
                    for r in k.ribs
                ]
                layers.append(Grid(h, m, *ribs, name=k.name))
        return Wall(*layers, datum=self.datum, offset=offset)


class SectionInput(_Input):
    kind: Literal["section"]
    abd: Annotated[list[Six], Field(min_length=6, max_length=6)]
    shear: Pair | None = None
    areal_mass: NonNegativeFloat | None = None
    thermal: Six | None = None
    pitch: Pair | None = None
    height: PositiveFloat | None = None

    def build(self):
        return Section(**self.model_dump(exclude={"kind"}))


def record(wall, materials):
    """Keep expansion and density unknown when the drawing leaves them out."""
    if wall.shape:
        raise ValueError("Choose one scalar wall to serialize.")
    if not isinstance(wall, Wall):
        values = {k: getattr(wall, k) for k in SectionInput.model_fields if k != "kind"}
        return dict(
            kind="section",
            **{k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in values.items()},
        )
    layers = []
    for layer in wall.layers:
        data = asdict(layer)
        if isinstance(layer, Core):
            data["kind"] = "core"
        else:
            props = data["material"]
            key = next((name for name, v in materials.items() if v == props), None)
            if key is None:
                key = f"material{len(materials) + 1}"
                materials[key] = props
            data["material"] = key
            data["kind"] = "sheet" if isinstance(layer, Sheet) else "grid"
            if isinstance(layer, Grid):
                data["ribs"] = list(data["ribs"])
        layers.append(data)
    return dict(layers=layers, datum=wall.datum, offset=wall.offset)
