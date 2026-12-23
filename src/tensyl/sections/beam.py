"""Beam-section stiffness value objects for tangent-plane homogenization."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from math import isclose
from typing import Any

from tensyl.core._validation import (
    finite_number,
    optional_nonnegative_number,
    optional_positive_number,
    positive_number,
    readonly_mapping,
)


@dataclass(frozen=True, slots=True, kw_only=True)
class BeamProfile:
    """Geometry for axial stress recovery in a homogeneous member.

    z_min and z_max are the inward and outward extents about the centroid
    along the wall normal. Iy is the centroidal second moment for bending
    out of the tangent plane.
    """

    area: float
    Iy: float
    z_min: float
    z_max: float

    def __post_init__(self):
        for key in ("area", "Iy"):
            object.__setattr__(self, key, positive_number(getattr(self, key), name=key))
        for key in ("z_min", "z_max"):
            object.__setattr__(self, key, finite_number(getattr(self, key), name=key))
        if not self.z_min < 0.0 < self.z_max:
            raise ValueError("The fiber limits must straddle the member centroid.")
        # Integrate (z-z_min)(z_max-z) >= 0 over the area, using mean z=0.
        if self.Iy > self.area * (-self.z_min * self.z_max) * (1.0 + 1.0e-12):
            raise ValueError("Iy exceeds the bound from area and fiber extents.")


@dataclass(frozen=True, slots=True)
class BeamSection:
    """Centroidal beam-section stiffnesses for a tangent-plane stiffener member.

    ``EA`` is the axial stiffness, ``EIy`` is the out-of-plane bending stiffness,
    ``EIz`` is the in-plane bending stiffness retained for provenance, and
    ``GJ`` is the torsional stiffness. ``kGAy`` and ``kGAz`` are optional shear
    stiffnesses in the member-local in-plane transverse and normal directions.
    Tensyl expects stiffness products in a consistent unit system; it does not
    calculate them from cross-section dimensions. ``mass_per_length`` is
    optional, but a homogenized cell reports areal mass only when every member
    section and the skin supply mass.

    Attributes:
        EA: Positive axial stiffness.
        EIy: Positive bending stiffness about the member-local ``y`` axis.
        EIz: Positive bending stiffness about the member-local ``z`` axis.
        GJ: Positive torsional stiffness.
        kGAy: Optional positive shear stiffness in the member-local ``y``
            direction.
        kGAz: Optional positive shear stiffness in the member-local ``z``
            direction.
        EIyz: Product bending stiffness. The ``EIy/EIz/EIyz`` block must be
            positive definite.
        mass_per_length: Optional nonnegative mass per unit member length,
            such as ``density * area``.
        thermal_expansion: Optional uniform axial expansion per temperature increment.
            None means unknown. Intrinsic thermal curvature is not represented.
        profile: Optional geometry retained by homogeneous section builders.
        metadata: Read-only provenance metadata carried into homogenized
            results.
    """

    EA: float
    EIy: float
    EIz: float
    GJ: float
    kGAy: float | None = None
    kGAz: float | None = None
    EIyz: float = 0.0
    mass_per_length: float | None = None
    metadata: Mapping[str, Any] = field(default_factory=dict)

    thermal_expansion: float | None = None
    profile: BeamProfile | None = field(default=None, kw_only=True, compare=False)

    def __post_init__(self) -> None:
        if self.thermal_expansion is not None:
            object.__setattr__(
                self,
                "thermal_expansion",
                finite_number(self.thermal_expansion, name="thermal_expansion"),
            )
        object.__setattr__(self, "EA", positive_number(self.EA, name="EA"))
        object.__setattr__(self, "EIy", positive_number(self.EIy, name="EIy"))
        object.__setattr__(self, "EIz", positive_number(self.EIz, name="EIz"))
        object.__setattr__(self, "GJ", positive_number(self.GJ, name="GJ"))
        object.__setattr__(
            self,
            "kGAy",
            optional_positive_number(self.kGAy, name="kGAy"),
        )
        object.__setattr__(
            self,
            "kGAz",
            optional_positive_number(self.kGAz, name="kGAz"),
        )
        EIyz = finite_number(self.EIyz, name="EIyz")
        if self.EIy * self.EIz - EIyz**2 <= 0.0:
            msg = "section bending stiffness block must be positive definite."
            raise ValueError(msg)
        object.__setattr__(self, "EIyz", EIyz)
        object.__setattr__(
            self,
            "mass_per_length",
            optional_nonnegative_number(self.mass_per_length, name="mass_per_length"),
        )
        if self.profile is not None:
            if not isinstance(self.profile, BeamProfile):
                raise TypeError("Use a BeamProfile for homogeneous axial stress recovery.")
            if not isclose(self.EA / self.profile.area, self.EIy / self.profile.Iy, rel_tol=1.0e-9):
                raise ValueError("EA and EIy imply different moduli for this profile.")
        object.__setattr__(self, "metadata", readonly_mapping(self.metadata))


__all__ = ["BeamProfile", "BeamSection"]
