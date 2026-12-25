"""Place a repeating core between two faces."""

from __future__ import annotations

from tensyl.cells.grids import hexagonal_grid_cell, orthogrid_cell, star_cell
from tensyl.cells.members import CanonicalUnitCell
from tensyl.core.constitutive import (
    ABDStiffness,
    shift_reference_surface,
    superpose_abd_stiffnesses,
)
from tensyl.core.conventions import (
    Frame2D,
    StrainConvention,
)
from tensyl.sections.beam import BeamSection


def _sandwich_face_skin(
    *,
    bottom_face: ABDStiffness,
    top_face: ABDStiffness,
    bottom_face_to_reference: float,
    top_face_to_reference: float,
    source: str,
) -> ABDStiffness:
    return superpose_abd_stiffnesses(
        shift_reference_surface(bottom_face, bottom_face_to_reference),
        shift_reference_surface(top_face, top_face_to_reference),
        metadata={
            "source": source,
            "bottom_face_to_reference": float(bottom_face_to_reference),
            "top_face_to_reference": float(top_face_to_reference),
        },
    )


def sandwich_orthogrid_core_cell(
    *,
    bottom_face: ABDStiffness,
    top_face: ABDStiffness,
    bottom_face_to_reference: float,
    top_face_to_reference: float,
    e1_section: BeamSection,
    e2_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    core_axial_eccentricity: float = 0.0,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create an orthogrid-core sandwich cell with shifted faces.

    Args:
        bottom_face: Bottom face-sheet stiffness about its own reference
            surface.
        top_face: Top face-sheet stiffness about its own reference surface.
        bottom_face_to_reference: Signed shift from the bottom-face reference
            surface to the sandwich reference surface. This is the negative of
            Nemeth's bottom-face eccentricity.
        top_face_to_reference: Signed shift from the top-face reference surface
            to the sandwich reference surface. This is the negative of Nemeth's
            top-face eccentricity.
        e1_section: Section stiffness for core members along local ``e1``.
        e2_section: Section stiffness for core members along local ``e2``.
        e1_pitch: Core repeat span along local ``e1``.
        e2_pitch: Core repeat span along local ``e2``.
        core_axial_eccentricity: Signed offset from the sandwich reference
            surface to the core centroid along ``+n``. The default ``0.0``
            is Nemeth's choice: the reference surface sits at the core
            midplane. Set it whenever the face shifts above point at a
            different reference surface, or the core is not centered on it.
        frame: Optional cell frame. Defaults to the combined face stiffness
            frame.
        convention: Optional strain convention. Defaults to the combined face
            stiffness convention.

    Returns:
        Canonical orthogrid-core sandwich unit cell.

    Raises:
        ValueError: If shifts, dimensions, faces, frame, or convention validation
            fails.
    """

    skin = _sandwich_face_skin(
        bottom_face=bottom_face,
        top_face=top_face,
        bottom_face_to_reference=bottom_face_to_reference,
        top_face_to_reference=top_face_to_reference,
        source="sandwich_orthogrid_core_faces",
    )
    return orthogrid_cell(
        skin=skin,
        e1_section=e1_section,
        e2_section=e2_section,
        e1_pitch=e1_pitch,
        e2_pitch=e2_pitch,
        e1_axial_eccentricity=core_axial_eccentricity,
        e2_axial_eccentricity=core_axial_eccentricity,
        frame=frame,
        convention=convention,
    )


def sandwich_hexagonal_core_cell(
    *,
    bottom_face: ABDStiffness,
    top_face: ABDStiffness,
    bottom_face_to_reference: float,
    top_face_to_reference: float,
    e2_section: BeamSection,
    diagonal_section: BeamSection,
    e1_half_pitch: float,
    diagonal_e2_rise: float,
    e2_member_length: float,
    core_axial_eccentricity: float = 0.0,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create a hexagonal-core sandwich cell with shifted faces.

    Args:
        bottom_face: Bottom face-sheet stiffness about its own reference
            surface.
        top_face: Top face-sheet stiffness about its own reference surface.
        bottom_face_to_reference: Signed bottom-face-to-sandwich reference shift.
        top_face_to_reference: Signed top-face-to-sandwich reference shift.
        e2_section: Section stiffness for core members along local ``e2``.
        diagonal_section: Section stiffness for core diagonal members.
        e1_half_pitch: Nemeth's horizontal construction dimension ``a``.
        diagonal_e2_rise: Nemeth's diagonal rise ``b``.
        e2_member_length: Nemeth's vertical member length ``c``.
        core_axial_eccentricity: Signed offset from the sandwich reference
            surface to the core centroid along ``+n``. The default ``0.0``
            is Nemeth's choice: the reference surface sits at the core
            midplane. Set it whenever the face shifts above point at a
            different reference surface, or the core is not centered on it.
        frame: Optional cell frame. Defaults to the combined face stiffness
            frame.
        convention: Optional strain convention. Defaults to the combined face
            stiffness convention.

    Returns:
        Canonical hexagonal-core sandwich unit cell.

    Raises:
        ValueError: If shifts, dimensions, faces, frame, or convention
            validation fails.
    """

    skin = _sandwich_face_skin(
        bottom_face=bottom_face,
        top_face=top_face,
        bottom_face_to_reference=bottom_face_to_reference,
        top_face_to_reference=top_face_to_reference,
        source="sandwich_hexagonal_core_faces",
    )
    return hexagonal_grid_cell(
        skin=skin,
        e2_section=e2_section,
        positive_diagonal_section=diagonal_section,
        e1_half_pitch=e1_half_pitch,
        diagonal_e2_rise=diagonal_e2_rise,
        e2_member_length=e2_member_length,
        e2_axial_eccentricity=core_axial_eccentricity,
        diagonal_axial_eccentricity=core_axial_eccentricity,
        frame=frame,
        convention=convention,
    )


def sandwich_star_core_cell(
    *,
    bottom_face: ABDStiffness,
    top_face: ABDStiffness,
    bottom_face_to_reference: float,
    top_face_to_reference: float,
    e1_section: BeamSection,
    diagonal_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    core_axial_eccentricity: float = 0.0,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create a star-core sandwich cell with shifted faces.

    Args:
        bottom_face: Bottom face-sheet stiffness about its own reference
            surface.
        top_face: Top face-sheet stiffness about its own reference surface.
        bottom_face_to_reference: Signed bottom-face-to-sandwich reference shift.
        top_face_to_reference: Signed top-face-to-sandwich reference shift.
        e1_section: Section stiffness for core members along local ``e1``.
        diagonal_section: Section stiffness for core diagonal members.
        e1_pitch: Nemeth's star base dimension ``B``.
        e2_pitch: Nemeth's star height dimension ``H``.
        core_axial_eccentricity: Signed offset from the sandwich reference
            surface to the core centroid along ``+n``. The default ``0.0``
            is Nemeth's choice: the reference surface sits at the core
            midplane. Set it whenever the face shifts above point at a
            different reference surface, or the core is not centered on it.
        frame: Optional cell frame. Defaults to the combined face stiffness
            frame.
        convention: Optional strain convention. Defaults to the combined face
            stiffness convention.

    Returns:
        Canonical star-core sandwich unit cell.

    Raises:
        ValueError: If shifts, dimensions, faces, frame, or convention
            validation fails.
    """

    skin = _sandwich_face_skin(
        bottom_face=bottom_face,
        top_face=top_face,
        bottom_face_to_reference=bottom_face_to_reference,
        top_face_to_reference=top_face_to_reference,
        source="sandwich_star_core_faces",
    )
    return star_cell(
        skin=skin,
        e1_section=e1_section,
        positive_diagonal_section=diagonal_section,
        e1_pitch=e1_pitch,
        e2_pitch=e2_pitch,
        e1_axial_eccentricity=core_axial_eccentricity,
        diagonal_axial_eccentricity=core_axial_eccentricity,
        frame=frame,
        convention=convention,
    )
