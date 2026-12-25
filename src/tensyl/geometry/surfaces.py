"""Dimensions of straight and spherical meridians. All stations use fractions."""

from dataclasses import dataclass

import numpy as np

from tensyl.core._validation import positive_number


@dataclass(frozen=True, slots=True)
class Cylinder:
    """A circular barrel with a positive radius and axial length."""

    radius: float
    length: float
    label: str = "cylinder"

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "radius",
            positive_number(self.radius, name="radius", finite_and_positive_message=False),
        )
        object.__setattr__(self, "length", positive_number(self.length, name="length"))


@dataclass(frozen=True, slots=True)
class Sphere:
    """A complete sphere from one pole to the other."""

    radius: float
    label: str = "sphere"

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "radius",
            positive_number(self.radius, name="radius", finite_and_positive_message=False),
        )


@dataclass(frozen=True, slots=True)
class SphericalCap:
    """A cap from its pole through the specified polar angle in radians."""

    radius: float
    half_angle_rad: float = np.pi
    label: str = "spherical_cap"

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "radius",
            positive_number(self.radius, name="radius", finite_and_positive_message=False),
        )
        half_angle = positive_number(
            self.half_angle_rad, name="half_angle_rad", finite_and_positive_message=False
        )
        if half_angle > np.pi:
            msg = "half_angle_rad must be less than or equal to pi."
            raise ValueError(msg)
        object.__setattr__(self, "half_angle_rad", half_angle)


@dataclass(frozen=True, slots=True)
class ConicalFrustum:
    """A straight generator between two positive end radii."""

    radius_start: float
    radius_end: float
    length: float
    label: str = "conical_frustum"

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "radius_start",
            positive_number(
                self.radius_start, name="radius_start", finite_and_positive_message=False
            ),
        )
        object.__setattr__(
            self,
            "radius_end",
            positive_number(self.radius_end, name="radius_end", finite_and_positive_message=False),
        )
        object.__setattr__(
            self,
            "length",
            positive_number(self.length, name="length", finite_and_positive_message=False),
        )

    @property
    def slope(self) -> float:
        """Return ``dr/dx`` for the linear radius law.

        Returns:
            The signed radius change per unit axial distance.
        """

        return (self.radius_end - self.radius_start) / self.length
