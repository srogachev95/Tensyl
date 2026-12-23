"""Controlled loads and restraints on a chain of shells."""

from __future__ import annotations

from dataclasses import dataclass
from math import cos, pi, sin
from typing import Literal

from tensyl.core._validation import finite_number


@dataclass(frozen=True, slots=True, kw_only=True)
class Edge:
    """Restrain selected components at an open circular edge.

    Each True holds that displacement at zero. Rotation holds the outward
    component of the meridional displacement slope. Tangential extension
    of the wall remains free at a clamped edge. Omit restraints at a pole.
    """

    axial: bool = False
    radial: bool = False
    circumferential: bool = False
    rotation: bool = False

    def __post_init__(self) -> None:
        for name in ("axial", "radial", "circumferential", "rotation"):
            if not isinstance(getattr(self, name), bool):
                raise TypeError(f"Edge {name} is a True/False restraint.")

    @classmethod
    def clamped(cls) -> Edge:
        """Fix all translations and wall rotation."""
        return cls(axial=True, radial=True, circumferential=True, rotation=True)


@dataclass(frozen=True, slots=True, kw_only=True)
class Case:
    """One axisymmetric load state on the shell reference surface.

    Pressure is internal minus external. Explicit caps on cut ends supply
    pressure thrust. axial_force is an additional balanced pair of total
    axial loads, positive in tension. extension is the imposed axial motion
    of a restrained end relative to a restrained start, positive for growth.
    delta_temperature is a uniform change over the entire assembly.
    """

    name: str
    pressure: float = 0.0
    caps: bool = False
    axial_force: float = 0.0
    extension: float = 0.0
    delta_temperature: float = 0.0

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("A case needs a nonempty name.")
        if not isinstance(self.caps, bool):
            raise TypeError("caps must be True or False.")
        for key in ("pressure", "axial_force", "extension", "delta_temperature"):
            object.__setattr__(self, key, finite_number(getattr(self, key), name=key))
        if self.extension and self.axial_force:
            raise ValueError("Choose axial_force or extension. They control the same motion.")


class ConvergenceError(RuntimeError):
    """A failed numerical equilibrium solve. No buckling conclusion follows."""


type Cut = Literal["start", "end"]
type Triple = tuple[float, float, float]


def _end(value):
    if value not in ("start", "end"):
        raise ValueError("Choose an open cut at 'start' or 'end'.")


@dataclass(frozen=True, slots=True, kw_only=True)
class RingLoad:
    """Dead force per reference radian at a cut, in axial, radial, azimuthal order.

    The density is cosine*cos(order*theta) + sine*sin(order*theta).
    Use Case.axial_force for balanced uniform axial loading.
    """

    order: int
    cosine: Triple = (0.0, 0.0, 0.0)
    sine: Triple = (0.0, 0.0, 0.0)
    at: Cut = "end"

    def __post_init__(self):
        _end(self.at)
        if type(self.order) is not int or self.order < 0:
            raise ValueError("RingLoad order must be a nonnegative integer.")
        for name in ("cosine", "sine"):
            values = tuple(finite_number(x, name=name) for x in getattr(self, name))
            if len(values) != 3:
                raise ValueError(f"{name} needs three force components per radian.")
            object.__setattr__(self, name, values)
        if self.order == 0 and any(self.sine):
            raise ValueError("Order zero has no sine component.")
        if self.order == 0 and self.cosine[0]:
            raise ValueError("Use Case.axial_force for uniform axial action.")

    def _ring(self, radius: float) -> RingLoad:
        return self


@dataclass(frozen=True, slots=True, kw_only=True)
class BendingMoment:
    """End moment from axial traction, with positive axial force at angle (radians)."""

    moment: float
    angle: float = 0.0
    at: Cut = "end"

    def __post_init__(self):
        _end(self.at)
        for name in ("moment", "angle"):
            object.__setattr__(self, name, finite_number(getattr(self, name), name=name))

    def _ring(self, radius: float) -> RingLoad:
        # Integral of R*cos(theta-angle) times the axial force is M.
        f = self.moment / (pi * radius)
        return RingLoad(
            at=self.at,
            order=1,
            cosine=(f * cos(self.angle), 0.0, 0.0),
            sine=(f * sin(self.angle), 0.0, 0.0),
        )


@dataclass(frozen=True, slots=True, kw_only=True)
class LateralForce:
    """Total transverse force, distributed uniformly in a fixed spatial direction."""

    force: float
    angle: float = 0.0
    at: Cut = "end"

    def __post_init__(self):
        _end(self.at)
        for name in ("force", "angle"):
            object.__setattr__(self, name, finite_number(getattr(self, name), name=name))

    def _ring(self, radius: float) -> RingLoad:
        f = self.force / (2 * pi)
        c, s = f * cos(self.angle), f * sin(self.angle)
        return RingLoad(at=self.at, order=1, cosine=(0.0, c, s), sine=(0.0, s, -c))


@dataclass(frozen=True, slots=True, kw_only=True)
class Torque:
    """Total reference torque about the axis, positive toward increasing azimuth."""

    torque: float
    at: Cut = "end"

    def __post_init__(self):
        _end(self.at)
        object.__setattr__(self, "torque", finite_number(self.torque, name="torque"))

    def _ring(self, radius: float) -> RingLoad:
        return RingLoad(at=self.at, order=0, cosine=(0.0, 0.0, self.torque / (2 * pi * radius)))


EndLoad = RingLoad | BendingMoment | LateralForce | Torque
