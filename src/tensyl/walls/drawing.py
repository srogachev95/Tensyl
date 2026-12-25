"""Dimensions on the drawing, before choosing a section model."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

from tensyl.cells import CanonicalUnitCell, orthogrid_cell
from tensyl.core._validation import finite_number, positive_number
from tensyl.materials import IsotropicMaterial, Ply, isotropic_plate
from tensyl.sections import blade_section


@dataclass(frozen=True, slots=True, kw_only=True)
class Skin[M: IsotropicMaterial | tuple[Ply, ...]]:
    """Uniform sheet. Offset locates its midplane relative to the reference.

    Positive offset is outward. A larger thickness at fixed offset
    moves the two faces by equal amounts in opposite directions.
    """

    thickness: float
    material: M
    offset: float = 0.0

    @staticmethod
    def laminate(plies: Iterable[Ply], *, offset: float = 0.0) -> Skin[tuple[Ply, ...]]:
        """Stack plies from inward to outward. Their thicknesses set the full gauge."""
        stack = tuple(plies)
        if not stack or not all(isinstance(ply, Ply) for ply in stack):
            raise ValueError("Supply at least one Ply from inward to outward.")
        return Skin(thickness=sum(p.thickness for p in stack), material=stack, offset=offset)

    def stiffness(self):
        """Integrate the layers about the drawing datum, including a signed offset."""
        from tensyl.core.constitutive import shift_reference_surface
        from tensyl.materials import laminate_plate

        plate = (
            laminate_plate(self.material)
            if isinstance(self.material, tuple)
            else isotropic_plate(self.material, self.thickness)
        )
        return shift_reference_surface(plate, -self.offset) if self.offset else plate

    def __post_init__(self) -> None:
        object.__setattr__(self, "offset", finite_number(self.offset, name="offset"))
        object.__setattr__(self, "thickness", positive_number(self.thickness, name="thickness"))
        if isinstance(self.material, tuple):
            if not self.material or not all(isinstance(p, Ply) for p in self.material):
                raise ValueError("Use Skin.laminate with a nonempty sequence of plies.")
            if self.thickness != sum(p.thickness for p in self.material):
                raise ValueError("Change ply thicknesses together with the total gauge.")
        elif not isinstance(self.material, IsotropicMaterial):
            raise TypeError("Skin requires an IsotropicMaterial or a tuple of plies.")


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
