"""Controlled loads and restraints on a chain of shells."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from math import cos, pi, sin
from typing import TYPE_CHECKING, Literal, NamedTuple

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core._validation import finite_number
from tensyl.core.typing import FloatArray
from tensyl.shells.drawing.fluids import Fill, Pressure, Profile
from tensyl.shells.drawing.lands import Pattern
from tensyl.shells.drawing.topology import Action

if TYPE_CHECKING:
    from tensyl.shells.element._mesh import Mesh


@dataclass(frozen=True, slots=True)
class Joint:
    """The common circle of two consecutive parts, named in assembly order."""

    left: str
    right: str

    def __post_init__(self) -> None:
        if (
            any(not isinstance(n, str) or not n.strip() for n in (self.left, self.right))
            or self.left == self.right
        ):
            raise ValueError("A joint needs two distinct part names in assembly order.")

    def _node(self, mesh: Mesh) -> int:
        a, b = mesh.spans.get(self.left), mesh.spans.get(self.right)
        if a is None or b is None or a.stop != b.start:
            raise ValueError(f"{self!r} needs two neighboring parts in assembly order.")
        return b.start

    def _held(self, mesh: Mesh, edge: Edge):
        x, r, h = mesh.translations[self._node(mesh)]
        for j, active in (
            (x, edge.axial),
            (r, edge.radial),
            (h, edge.circumferential),
            (r + 1, edge.rotation),
        ):
            if active:
                yield int(j)


class RingReaction(NamedTuple):
    """Integrated generalized actions in the coordinates restrained by Edge."""

    axial: float | FloatArray
    radial: float | FloatArray
    circumferential: float | FloatArray
    rotation: float | FloatArray


@dataclass(frozen=True, slots=True, kw_only=True)
class Edge:
    """Restrain selected components at an open cut or an interior joint.

    Each True holds that displacement at zero. Rotation holds the outward
    component of the meridional displacement slope at a cut, or the
    common rotation parameter at a joint. Tangential extension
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
    """One load state. Supply ring actions in loads, or pass them to solve.

    On a drawing with a single cavity, pressure specifies its differential.

    Pressure is internal minus external at x=0. pressure_gradient is
    its signed slope per length in the current axial coordinate. See
    MIT 2.016 Hydrodynamics (2005), Reading 2, p. 6 for hydrostatics.
    Apply this controlled field only over a full, sealed cavity. A gradient
    requires an explicit axial restraint. Explicit caps on cut ends supply
    pressure thrust. axial_force is an additional balanced pair of total
    axial loads, positive in tension. extension is the imposed axial motion
    of a restrained end relative to a restrained start, positive for growth.
    delta_temperature is a uniform change over the entire assembly.
    """

    name: str = field(kw_only=False)
    loads: tuple[RingAction | Action, ...] = ()
    pressure: float = 0.0
    pressure_gradient: float = 0.0
    caps: bool = False
    axial_force: float = 0.0
    extension: float = 0.0
    delta_temperature: float = 0.0
    cavities: Mapping[str, Fill | Pressure | float] = field(default_factory=dict)
    walls: Mapping[str, Pressure | Profile | float] = field(default_factory=dict)
    ends: Mapping[str, str] = field(default_factory=dict)
    acceleration: float = 0.0
    ambient_pressure: float = 0.0
    fill_control: Literal["fixed_mass", "fixed_level"] = "fixed_mass"
    dry_inertia: bool = False
    masses: Mapping[str, float] = field(default_factory=dict)
    increments: Mapping[str, float] = field(default_factory=dict)

    _balance: tuple[str, tuple[str, ...], float] | None = field(default=None, repr=False)

    @property
    def stage_inputs(self):
        return bool(
            self.cavities
            or self.walls
            or self.ends
            or self.acceleration
            or self.dry_inertia
            or self.ambient_pressure
            or self.masses
            or self.increments
            or self._balance
        )

    def _validate_pressures(self) -> None:
        for key in ("cavities", "walls"):
            for label, v in getattr(self, key).items():
                if isinstance(v, Fill) and key == "cavities":
                    continue
                if isinstance(v, Profile) and key == "walls":
                    continue
                if not isinstance(v, Pressure):
                    finite_number(v, name=label)

    def __post_init__(self) -> None:
        object.__setattr__(self, "loads", tuple(self.loads))
        if self.fill_control not in ("fixed_mass", "fixed_level"):
            raise ValueError("Choose fixed_mass or fixed_level.")
        if self.masses and not self.dry_inertia:
            raise ValueError("Set dry_inertia=True for attached masses.")
        for key in ("acceleration", "ambient_pressure"):
            finite_number(getattr(self, key), name=key)
        for key in ("cavities", "walls", "ends", "masses", "increments"):
            object.__setattr__(self, key, dict(getattr(self, key)))
        for value in self.masses.values():
            if finite_number(value, name="mass") < 0:
                raise ValueError("Mass cannot be negative.")
        for v in self.increments.values():
            finite_number(v, name="pressure increment")
        self._validate_pressures()
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("A case needs a nonempty name.")
        if not isinstance(self.caps, bool):
            raise TypeError("caps must be True or False.")
        for key in (
            "pressure",
            "pressure_gradient",
            "axial_force",
            "extension",
            "delta_temperature",
        ):
            object.__setattr__(self, key, finite_number(getattr(self, key), name=key))
        if self.extension and self.axial_force:
            raise ValueError("Choose axial_force or extension. They control the same motion.")

    def pressure_at(self, x: ArrayLike) -> FloatArray:
        """Evaluate signed pressure at spatial axial coordinates of any shape."""
        coords = np.asarray(x, dtype=float)
        if not np.isfinite(coords).all():
            raise ValueError("Use finite axial coordinates.")
        return np.asarray(self.pressure + self.pressure_gradient * coords)


class ConvergenceError(RuntimeError):
    """A failed numerical equilibrium solve. No buckling conclusion follows."""


type Location = str | Joint
type Triple = tuple[float, float, float]


def _location(value: Location) -> None:
    if not isinstance(value, Joint) and (not isinstance(value, str) or not value.strip()):
        raise ValueError("Choose an open cut at 'start' or 'end', or a Joint.")


@dataclass(frozen=True, slots=True, kw_only=True)
class RingLoad:
    """Dead force per reference radian at a cut or joint, in axial, radial, azimuthal order.

    The density is cosine*cos(order*theta) + sine*sin(order*theta).
    Use Case.axial_force for balanced uniform axial loading.
    """

    order: int = 0
    pattern: Pattern | None = None
    measure: Literal["total", "per_length"] = "total"
    cosine: Triple = (0.0, 0.0, 0.0)
    sine: Triple = (0.0, 0.0, 0.0)
    at: Location = "end"

    def __post_init__(self) -> None:
        _location(self.at)
        if type(self.order) is not int or self.order < 0:
            raise ValueError("RingLoad order must be a nonnegative integer.")
        for name in ("cosine", "sine"):
            values = tuple(finite_number(x, name=name) for x in getattr(self, name))
            if len(values) != 3:
                raise ValueError(f"{name} needs three force components per radian.")
            object.__setattr__(self, name, values)
        if self.order == 0 and any(self.sine):
            raise ValueError("Order zero has no sine component.")
        if self.measure not in ("total", "per_length") or (
            self.pattern is None and self.measure != "total"
        ):
            raise ValueError("Use total or per_length on patterned actions only.")
        if self.pattern is not None and (not isinstance(self.pattern, Pattern) or self.order):
            raise ValueError("Use a Pattern or a single harmonic separately.")

    def _ring(self, radius: float) -> RingLoad:
        return self


@dataclass(frozen=True, slots=True, kw_only=True)
class BendingMoment:
    """Ring moment from axial traction, with positive axial force at angle (radians)."""

    moment: float
    angle: float = 0.0
    at: Location = "end"

    def __post_init__(self) -> None:
        _location(self.at)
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
    at: Location = "end"

    def __post_init__(self) -> None:
        _location(self.at)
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
    at: Location = "end"

    def __post_init__(self) -> None:
        _location(self.at)
        object.__setattr__(self, "torque", finite_number(self.torque, name="torque"))

    def _ring(self, radius: float) -> RingLoad:
        return RingLoad(at=self.at, order=0, cosine=(0.0, 0.0, self.torque / (2 * pi * radius)))


RingAction = RingLoad | BendingMoment | LateralForce | Torque
