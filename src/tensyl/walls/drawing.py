"""Dimensions on the drawing, before choosing a section model."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from tensyl.cells import CanonicalUnitCell, orthogrid_cell
from tensyl.core._validation import finite_number, positive_number
from tensyl.materials import IsotropicMaterial, isotropic_plate
from tensyl.sections import blade_section


@dataclass(frozen=True, slots=True, kw_only=True)
class Skin:
    """Uniform sheet. Offset locates its midplane relative to the reference.

    Positive offset is outward. A larger thickness at fixed offset
    moves the two faces by equal amounts in opposite directions.
    """

    thickness: float
    material: IsotropicMaterial
    offset: float = 0.0

    def __post_init__(self) -> None:
        object.__setattr__(self, "offset", finite_number(self.offset, name="offset"))
        object.__setattr__(self, "thickness", positive_number(self.thickness, name="thickness"))
        if not isinstance(self.material, IsotropicMaterial):
            raise TypeError("Skin requires an IsotropicMaterial.")


@dataclass(frozen=True, slots=True, kw_only=True)
class Ribs:
    """A family of blades. Pitch is measured normal to the ribs, center to center."""

    width: float
    pitch: float

    def __post_init__(self) -> None:
        for name in ("width", "pitch"):
            object.__setattr__(self, name, positive_number(getattr(self, name), name=name))
        if self.width >= self.pitch:
            raise ValueError("Rib width must be smaller than pitch to leave a skin bay.")


@dataclass(frozen=True, slots=True, kw_only=True)
class Orthogrid:
    """A skin and two intersecting families of integral rectangular blades.

    Stringers run along axis 1. Rings run along axis 2. Total height includes
    the skin. The reference is the skin midplane, with +n pointing outward.
    Both rib families use the same material and stop at the same height.
    """

    skin_thickness: float
    total_height: float
    stringers: Ribs
    rings: Ribs
    material: IsotropicMaterial
    side: Literal["inward", "outward"]

    def __post_init__(self) -> None:
        for name in ("skin_thickness", "total_height"):
            object.__setattr__(self, name, positive_number(getattr(self, name), name=name))
        if self.side not in ("inward", "outward"):
            raise ValueError("Choose side='inward' or side='outward' relative to the skin.")
        if self.total_height <= self.skin_thickness:
            raise ValueError("total_height includes the skin and must exceed skin_thickness.")
        if not isinstance(self.material, IsotropicMaterial):
            raise TypeError("Orthogrid requires an IsotropicMaterial.")
        if not isinstance(self.stringers, Ribs) or not isinstance(self.rings, Ribs):
            raise TypeError("Specify stringers and rings with Ribs(width=..., pitch=...).")

    @property
    def web_height(self) -> float:
        """Clear blade height from skin face to rib tip."""
        return self.total_height - self.skin_thickness

    @property
    def eccentricity(self) -> float:
        """Signed blade centroid from the skin midplane, positive outward."""
        return (-0.5 if self.side == "inward" else 0.5) * self.total_height

    @property
    def areal_mass(self) -> float | None:
        """Flat repeat mass per area, counting the common blade volume once.

        The fraction of the web layer occupied by material is the union of
        two perpendicular strips. Omit fillets, welds and curvature corrections.
        """
        if self.material.density is None:
            return None
        u = self.stringers.width / self.stringers.pitch
        v = self.rings.width / self.rings.pitch
        return self.material.density * (self.skin_thickness + self.web_height * (u + v - u * v))

    def unit_cell(self) -> CanonicalUnitCell:
        """Build the affine beam cell for Nemeth's first approximation.

        Both members run through the intersection. The cell's additive
        beam mass therefore includes the crossing twice. Use the drawing's
        areal mass for an integral machined wall.
        """
        return orthogrid_cell(
            skin=isotropic_plate(self.material, self.skin_thickness),
            e1_section=blade_section(
                material=self.material, height=self.web_height, thickness=self.stringers.width
            ).section,
            e2_section=blade_section(
                material=self.material, height=self.web_height, thickness=self.rings.width
            ).section,
            e1_pitch=self.rings.pitch,
            e2_pitch=self.stringers.pitch,
            e1_axial_eccentricity=self.eccentricity,
            e2_axial_eccentricity=self.eccentricity,
        )
