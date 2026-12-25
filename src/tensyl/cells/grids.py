"""Place repeating rib grids in the tangent plane."""

from __future__ import annotations

from typing import Literal

import numpy as np

from tensyl.cells.members import BeamMember, CanonicalUnitCell, CellEdge, CellNode, CellVector
from tensyl.cells.placement import (
    cell_frame_and_convention,
    graph_unit_cell,
    paired_oblique_members,
    repeat_geometry,
    same_or_second,
    same_or_value,
)
from tensyl.core._validation import positive_number
from tensyl.core.constitutive import (
    ABDStiffness,
)
from tensyl.core.conventions import (
    Frame2D,
    StrainConvention,
)
from tensyl.sections.beam import BeamSection


def orthogrid_cell(
    *,
    skin: ABDStiffness,
    e1_section: BeamSection,
    e2_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    e1_axial_eccentricity: float,
    e2_axial_eccentricity: float,
    e1_shear_eccentricity: float | None = None,
    e2_shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create an orthogrid with members aligned to local ``e1`` and ``e2``.

    ``e1_pitch`` and ``e2_pitch`` are the repeat-box dimensions measured along
    those axes. The distance between ``e1`` members is therefore ``e2_pitch``,
    and vice versa.

    Args:
        skin: Baseline skin stiffness.
        e1_section: Section stiffness for members running along local ``e1``.
        e2_section: Section stiffness for members running along local ``e2``.
        e1_pitch: Positive basic-cell span along local ``e1``.
        e2_pitch: Positive basic-cell span along local ``e2``.
        e1_axial_eccentricity: Signed ``e1`` family offset for axial response.
        e2_axial_eccentricity: Signed ``e2`` family offset for axial response.
        e1_shear_eccentricity: Optional ``e1`` offset for in-plane shear.
        e2_shear_eccentricity: Optional ``e2`` offset for in-plane shear.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical orthogrid unit cell.

    Raises:
        ValueError: If a pitch, eccentricity, frame, or convention validation
            fails.
    """

    pitch_e1 = positive_number(e1_pitch, name="e1_pitch")
    pitch_e2 = positive_number(e2_pitch, name="e2_pitch")
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    # Each member spans its coordinate pitch, so length / area reduces to the
    # reciprocal pitch normal to that family.
    return CanonicalUnitCell(
        area=pitch_e1 * pitch_e2,
        skin=skin,
        members=(
            BeamMember(
                section=e1_section,
                length=pitch_e1,
                angle_rad=0.0,
                axial_eccentricity=e1_axial_eccentricity,
                shear_eccentricity=e1_shear_eccentricity,
                label="e1",
            ),
            BeamMember(
                section=e2_section,
                length=pitch_e2,
                angle_rad=np.pi / 2.0,
                axial_eccentricity=e2_axial_eccentricity,
                shear_eccentricity=e2_shear_eccentricity,
                label="e2",
            ),
        ),
        frame=cell_frame,
        convention=cell_convention,
        geometry=repeat_geometry(
            nodes=(
                (-0.5 * pitch_e1, -0.5 * pitch_e2),
                (0.5 * pitch_e1, -0.5 * pitch_e2),
                (0.5 * pitch_e1, 0.5 * pitch_e2),
                (-0.5 * pitch_e1, 0.5 * pitch_e2),
            ),
            edges=(
                (0, 1, "e1", "e1-bottom"),
                (3, 2, "e1", "e1-top"),
                (0, 3, "e2", "e2-left"),
                (1, 2, "e2", "e2-right"),
            ),
            repeat_vectors=((pitch_e1, 0.0), (0.0, pitch_e2)),
            boundary=(0, 1, 2, 3),
        ),
        metadata={
            "source": "orthogrid",
            "e1_pitch": pitch_e1,
            "e2_pitch": pitch_e2,
        },
    )


def equilateral_isogrid_cell(
    *,
    skin: ABDStiffness,
    member_section: BeamSection,
    side_length: float,
    axial_eccentricity: float,
    shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create an equilateral isogrid cell with three identical families.

    Args:
        skin: Baseline skin stiffness.
        member_section: Section stiffness for all three families.
        side_length: Positive equilateral-triangle side length.
        axial_eccentricity: Signed effective offset for axial response along ``+n``.
        shear_eccentricity: Optional signed effective offset for in-plane shear.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical cell with members at 0 and +/-60 degrees.

    Raises:
        ValueError: If side length, eccentricity, frame, or convention
            validation
            fails.
    """

    p = positive_number(side_length, name="side_length")
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    height = np.sqrt(3.0) * p / 2.0
    # The three directions share one parallelogram cell area. Multiplicity is
    # left at one because the cell already contains one representative member
    # from each family.
    return CanonicalUnitCell(
        area=p * height,
        skin=skin,
        members=(
            BeamMember(
                section=member_section,
                length=p,
                angle_rad=0.0,
                axial_eccentricity=axial_eccentricity,
                shear_eccentricity=shear_eccentricity,
                label="e1",
            ),
            BeamMember(
                section=member_section,
                length=p,
                angle_rad=np.pi / 3.0,
                axial_eccentricity=axial_eccentricity,
                shear_eccentricity=shear_eccentricity,
                label="positive_diagonal",
            ),
            BeamMember(
                section=member_section,
                length=p,
                angle_rad=-np.pi / 3.0,
                axial_eccentricity=axial_eccentricity,
                shear_eccentricity=shear_eccentricity,
                label="negative_diagonal",
            ),
        ),
        frame=cell_frame,
        convention=cell_convention,
        geometry=repeat_geometry(
            nodes=((0.0, 0.0), (p, 0.0), (0.5 * p, height)),
            edges=(
                (0, 1, "e1", "e1"),
                (0, 2, "positive_diagonal", "+60"),
                (1, 2, "negative_diagonal", "-60"),
            ),
            repeat_vectors=((p, 0.0), (0.5 * p, height)),
            boundary=(0, 1, 2),
        ),
        metadata={"source": "equilateral_isogrid", "side_length": p},
    )


def braced_orthogrid_cell(
    *,
    skin: ABDStiffness,
    e1_section: BeamSection,
    e2_section: BeamSection,
    positive_diagonal_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    e1_axial_eccentricity: float,
    e2_axial_eccentricity: float,
    diagonal_axial_eccentricity: float,
    e1_shear_eccentricity: float | None = None,
    e2_shear_eccentricity: float | None = None,
    diagonal_shear_eccentricity: float | None = None,
    negative_diagonal_section: BeamSection | None = None,
    negative_diagonal_axial_eccentricity: float | None = None,
    negative_diagonal_shear_eccentricity: float | None = None,
    diagonal_pattern: Literal["double", "single"] = "double",
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create a braced orthogrid with alternating or crossed braces.

    Args:
        skin: Baseline skin stiffness.
        e1_section: Section stiffness for members running along local ``e1``.
        e2_section: Section stiffness for members running along local ``e2``.
        positive_diagonal_section: Section stiffness for the positive diagonal.
        e1_pitch: Basic-bay span along local ``e1``; Nemeth's ``Lx``.
        e2_pitch: Basic-bay span along local ``e2``; Nemeth's ``Ly``.
        e1_axial_eccentricity: Signed ``e1`` family offset for axial response.
        e2_axial_eccentricity: Signed ``e2`` family offset for axial response.
        diagonal_axial_eccentricity: Signed positive-diagonal offset for axial
            response.
        e1_shear_eccentricity: Optional ``e1`` offset for in-plane shear.
        e2_shear_eccentricity: Optional ``e2`` offset for in-plane shear.
        diagonal_shear_eccentricity: Optional positive-diagonal shear offset.
        negative_diagonal_section: Optional negative-diagonal section.
        negative_diagonal_axial_eccentricity: Optional negative-diagonal axial
            offset.
        negative_diagonal_shear_eccentricity: Optional negative-diagonal shear
            offset.
        diagonal_pattern: ``"double"`` for Nemeth figure 14 or ``"single"``
            for the alternating figure-16 pattern.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical braced orthogrid unit cell.

    Raises:
        ValueError: If a pitch is invalid or ``diagonal_pattern`` is not
            ``"double"`` or ``"single"``.
    """

    pitch_e1 = positive_number(e1_pitch, name="e1_pitch")
    pitch_e2 = positive_number(e2_pitch, name="e2_pitch")
    if diagonal_pattern not in {"double", "single"}:
        msg = "diagonal_pattern must be 'double' or 'single'."
        raise ValueError(msg)
    diagonal_length = float(np.hypot(pitch_e1, pitch_e2))
    diagonal_angle = float(np.arctan2(pitch_e2, pitch_e1))
    single = diagonal_pattern == "single"
    member_scale = 2.0 if single else 1.0
    orthogonal_multiplicity = 2.0 if single else 1.0
    cell_area = (4.0 if single else 1.0) * pitch_e1 * pitch_e2
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    if single:
        geometry = repeat_geometry(
            nodes=(
                (-pitch_e1, 0.0),
                (pitch_e1, 0.0),
                (0.0, -pitch_e2),
                (0.0, pitch_e2),
                (-pitch_e1, -pitch_e2),
                (pitch_e1, pitch_e2),
                (pitch_e1, -pitch_e2),
                (-pitch_e1, pitch_e2),
            ),
            edges=(
                (0, 1, "e1", "1-2"),
                (2, 3, "e2", "3-4"),
                (4, 5, "positive_diagonal", "5-6"),
                (4, 6, "e1", "5-7"),
                (4, 7, "e2", "5-8"),
                (6, 7, "negative_diagonal", "7-8"),
            ),
            repeat_vectors=((2.0 * pitch_e1, 0.0), (0.0, 2.0 * pitch_e2)),
            boundary=(4, 6, 5, 7),
        )
    else:
        geometry = repeat_geometry(
            nodes=(
                (-0.5 * pitch_e1, 0.0),
                (0.5 * pitch_e1, 0.0),
                (0.0, -0.5 * pitch_e2),
                (0.0, 0.5 * pitch_e2),
                (-0.5 * pitch_e1, -0.5 * pitch_e2),
                (0.5 * pitch_e1, 0.5 * pitch_e2),
                (0.5 * pitch_e1, -0.5 * pitch_e2),
                (-0.5 * pitch_e1, 0.5 * pitch_e2),
            ),
            edges=(
                (0, 1, "e1", "1-2"),
                (2, 3, "e2", "3-4"),
                (4, 5, "positive_diagonal", "5-6"),
                (6, 7, "negative_diagonal", "7-8"),
            ),
            repeat_vectors=((pitch_e1, 0.0), (0.0, pitch_e2)),
            boundary=(4, 6, 5, 7),
        )
    return CanonicalUnitCell(
        area=cell_area,
        skin=skin,
        members=(
            BeamMember(
                section=e1_section,
                length=member_scale * pitch_e1,
                angle_rad=0.0,
                axial_eccentricity=e1_axial_eccentricity,
                shear_eccentricity=e1_shear_eccentricity,
                multiplicity=orthogonal_multiplicity,
                label="e1",
            ),
            BeamMember(
                section=e2_section,
                length=member_scale * pitch_e2,
                angle_rad=np.pi / 2.0,
                axial_eccentricity=e2_axial_eccentricity,
                shear_eccentricity=e2_shear_eccentricity,
                multiplicity=orthogonal_multiplicity,
                label="e2",
            ),
            *paired_oblique_members(
                section=positive_diagonal_section,
                opposite_section=negative_diagonal_section,
                length=member_scale * diagonal_length,
                angle_rad=diagonal_angle,
                axial_eccentricity=diagonal_axial_eccentricity,
                shear_eccentricity=diagonal_shear_eccentricity,
                opposite_axial_eccentricity=negative_diagonal_axial_eccentricity,
                opposite_shear_eccentricity=negative_diagonal_shear_eccentricity,
                positive_label="positive_diagonal",
                negative_label="negative_diagonal",
            ),
        ),
        frame=cell_frame,
        convention=cell_convention,
        geometry=geometry,
        metadata={
            "source": "braced_orthogrid",
            "diagonal_pattern": diagonal_pattern,
            "e1_pitch": pitch_e1,
            "e2_pitch": pitch_e2,
        },
    )


def diamond_cell(
    *,
    skin: ABDStiffness,
    e1_section: BeamSection,
    positive_diagonal_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    e1_axial_eccentricity: float,
    diagonal_axial_eccentricity: float,
    e1_shear_eccentricity: float | None = None,
    diagonal_shear_eccentricity: float | None = None,
    negative_diagonal_section: BeamSection | None = None,
    negative_diagonal_axial_eccentricity: float | None = None,
    negative_diagonal_shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create Nemeth's figure-15 diamond pattern without an ``e2`` family.

    ``e1_pitch`` and ``e2_pitch`` are the rectangular repeat spans. The
    pattern contains one ``e1`` member family and two mirrored diagonal
    families; it is not an orthogrid with a nearly-zero ``e2`` stiffness.

    Args:
        skin: Baseline skin stiffness.
        e1_section: Section stiffness for members running along local ``e1``.
        positive_diagonal_section: Section for the positive diagonal family.
        e1_pitch: Rectangular repeat span along local ``e1``.
        e2_pitch: Rectangular repeat span along local ``e2``.
        e1_axial_eccentricity: Signed ``e1`` family offset for axial response.
        diagonal_axial_eccentricity: Positive-diagonal axial offset.
        e1_shear_eccentricity: Optional ``e1`` offset for in-plane shear.
        diagonal_shear_eccentricity: Optional positive-diagonal shear offset.
        negative_diagonal_section: Optional negative-diagonal section.
        negative_diagonal_axial_eccentricity: Optional negative-diagonal axial
            offset.
        negative_diagonal_shear_eccentricity: Optional negative-diagonal shear
            offset.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical figure-15 diamond cell.

    Raises:
        ValueError: If a pitch, eccentricity, frame, or convention validation
            fails.
    """

    pitch_e1 = positive_number(e1_pitch, name="e1_pitch")
    pitch_e2 = positive_number(e2_pitch, name="e2_pitch")
    diagonal_length = float(np.hypot(pitch_e1, pitch_e2))
    diagonal_angle = float(np.arctan2(pitch_e2, pitch_e1))
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    return CanonicalUnitCell(
        area=pitch_e1 * pitch_e2,
        skin=skin,
        members=(
            BeamMember(
                section=e1_section,
                length=pitch_e1,
                angle_rad=0.0,
                axial_eccentricity=e1_axial_eccentricity,
                shear_eccentricity=e1_shear_eccentricity,
                label="e1",
            ),
            *paired_oblique_members(
                section=positive_diagonal_section,
                opposite_section=negative_diagonal_section,
                length=diagonal_length,
                angle_rad=diagonal_angle,
                axial_eccentricity=diagonal_axial_eccentricity,
                shear_eccentricity=diagonal_shear_eccentricity,
                opposite_axial_eccentricity=negative_diagonal_axial_eccentricity,
                opposite_shear_eccentricity=negative_diagonal_shear_eccentricity,
                positive_label="positive_diagonal",
                negative_label="negative_diagonal",
            ),
        ),
        frame=cell_frame,
        convention=cell_convention,
        geometry=repeat_geometry(
            nodes=(
                (-0.5 * pitch_e1, -0.5 * pitch_e2),
                (0.5 * pitch_e1, -0.5 * pitch_e2),
                (0.5 * pitch_e1, 0.5 * pitch_e2),
                (-0.5 * pitch_e1, 0.5 * pitch_e2),
            ),
            edges=(
                (0, 1, "e1", "e1-bottom"),
                (3, 2, "e1", "e1-top"),
                (0, 2, "positive_diagonal", "positive-diagonal"),
                (1, 3, "negative_diagonal", "negative-diagonal"),
            ),
            repeat_vectors=((pitch_e1, 0.0), (0.0, pitch_e2)),
            boundary=(0, 1, 2, 3),
        ),
        metadata={"source": "diamond", "e1_pitch": pitch_e1, "e2_pitch": pitch_e2},
    )


def isosceles_triangle_grid_cell(
    *,
    skin: ABDStiffness,
    e1_section: BeamSection,
    positive_diagonal_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    e1_axial_eccentricity: float,
    diagonal_axial_eccentricity: float,
    e1_shear_eccentricity: float | None = None,
    diagonal_shear_eccentricity: float | None = None,
    negative_diagonal_section: BeamSection | None = None,
    negative_diagonal_axial_eccentricity: float | None = None,
    negative_diagonal_shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create an isosceles-triangle grid cell.

    Args:
        skin: Baseline skin stiffness.
        e1_section: Section stiffness for members running along local ``e1``.
        positive_diagonal_section: Section stiffness for the positive diagonal.
        e1_pitch: Triangle base along local ``e1``; Nemeth's ``Lx``.
        e2_pitch: Triangle height along local ``e2``; Nemeth's ``Ly``.
        e1_axial_eccentricity: Signed ``e1`` family offset for axial response.
        diagonal_axial_eccentricity: Positive-diagonal axial offset.
        e1_shear_eccentricity: Optional ``e1`` offset for in-plane shear.
        diagonal_shear_eccentricity: Optional positive-diagonal shear offset.
        negative_diagonal_section: Optional negative-diagonal section.
        negative_diagonal_axial_eccentricity: Optional negative-diagonal axial
            offset.
        negative_diagonal_shear_eccentricity: Optional negative-diagonal shear
            offset.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical isosceles-triangle grid unit cell.

    Raises:
        ValueError: If dimensions, eccentricities, frame, or convention
            validation fails.
    """

    b = positive_number(e1_pitch, name="e1_pitch")
    h = positive_number(e2_pitch, name="e2_pitch")
    diagonal_length = float(np.hypot(0.5 * b, h))
    diagonal_angle = float(np.arctan2(h, 0.5 * b))
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    # The base member plus mirrored diagonals represent one triangular repeat
    # area in the local tangent plane.
    return CanonicalUnitCell(
        area=b * h,
        skin=skin,
        members=(
            BeamMember(
                section=e1_section,
                length=b,
                angle_rad=0.0,
                axial_eccentricity=e1_axial_eccentricity,
                shear_eccentricity=e1_shear_eccentricity,
                label="e1",
            ),
            *paired_oblique_members(
                section=positive_diagonal_section,
                opposite_section=negative_diagonal_section,
                length=diagonal_length,
                angle_rad=diagonal_angle,
                axial_eccentricity=diagonal_axial_eccentricity,
                shear_eccentricity=diagonal_shear_eccentricity,
                opposite_axial_eccentricity=negative_diagonal_axial_eccentricity,
                opposite_shear_eccentricity=negative_diagonal_shear_eccentricity,
                positive_label="positive_diagonal",
                negative_label="negative_diagonal",
            ),
        ),
        frame=cell_frame,
        convention=cell_convention,
        # Table 6 cuts each diagonal halfway between stringer rows. A staggered
        # lattice reconnects those pieces into the continuous grid in figure 17.
        geometry=repeat_geometry(
            nodes=(
                (-0.5 * b, 0.0),
                (0.5 * b, 0.0),
                (-0.25 * b, -0.5 * h),
                (0.25 * b, 0.5 * h),
                (0.25 * b, -0.5 * h),
                (-0.25 * b, 0.5 * h),
                (-0.5 * b, -h / 3.0),
                (0.0, -2.0 * h / 3.0),
                (0.5 * b, -h / 3.0),
                (0.5 * b, h / 3.0),
                (0.0, 2.0 * h / 3.0),
                (-0.5 * b, h / 3.0),
            ),
            edges=(
                (0, 1, "e1", "1-2"),
                (2, 3, "positive_diagonal", "3-4"),
                (4, 5, "negative_diagonal", "5-6"),
            ),
            repeat_vectors=((b, 0.0), (0.5 * b, h)),
            boundary=(6, 7, 8, 9, 10, 11),
        ),
        metadata={"source": "isosceles_triangle_grid", "e1_pitch": b, "e2_pitch": h},
    )


def kagome_cell(
    *,
    skin: ABDStiffness,
    e1_section: BeamSection,
    positive_diagonal_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    e1_axial_eccentricity: float,
    diagonal_axial_eccentricity: float,
    e1_shear_eccentricity: float | None = None,
    diagonal_shear_eccentricity: float | None = None,
    negative_diagonal_section: BeamSection | None = None,
    negative_diagonal_axial_eccentricity: float | None = None,
    negative_diagonal_shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create a Kagome grid cell.

    Args:
        skin: Baseline skin stiffness.
        e1_section: Section stiffness for members running along local ``e1``.
        positive_diagonal_section: Section stiffness for the positive diagonal.
        e1_pitch: Kagome repeat width; Nemeth's ``Lx``.
        e2_pitch: Half of the Kagome repeat height; Nemeth's ``Ly``.
        e1_axial_eccentricity: Signed ``e1`` family offset for axial response.
        diagonal_axial_eccentricity: Positive-diagonal axial offset.
        e1_shear_eccentricity: Optional ``e1`` offset for in-plane shear.
        diagonal_shear_eccentricity: Optional positive-diagonal shear offset.
        negative_diagonal_section: Optional negative-diagonal section.
        negative_diagonal_axial_eccentricity: Optional negative-diagonal axial
            offset.
        negative_diagonal_shear_eccentricity: Optional negative-diagonal shear
            offset.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical Kagome unit cell.

    Raises:
        ValueError: If dimensions, eccentricities, frame, or convention
            validation fails.
    """

    b = positive_number(e1_pitch, name="e1_pitch")
    h = positive_number(e2_pitch, name="e2_pitch")
    diagonal_length = 2.0 * float(np.hypot(0.5 * b, h))
    diagonal_angle = float(np.arctan2(2.0 * h, b))
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    # The doubled e1 multiplicity reflects two horizontal members in the
    # Kagome repeat area without duplicating identical BeamMember objects.
    return CanonicalUnitCell(
        area=2.0 * b * h,
        skin=skin,
        members=(
            BeamMember(
                section=e1_section,
                length=b,
                angle_rad=0.0,
                axial_eccentricity=e1_axial_eccentricity,
                shear_eccentricity=e1_shear_eccentricity,
                multiplicity=2.0,
                label="e1",
            ),
            *paired_oblique_members(
                section=positive_diagonal_section,
                opposite_section=negative_diagonal_section,
                length=diagonal_length,
                angle_rad=diagonal_angle,
                axial_eccentricity=diagonal_axial_eccentricity,
                shear_eccentricity=diagonal_shear_eccentricity,
                opposite_axial_eccentricity=negative_diagonal_axial_eccentricity,
                opposite_shear_eccentricity=negative_diagonal_shear_eccentricity,
                positive_label="positive_diagonal",
                negative_label="negative_diagonal",
            ),
        ),
        frame=cell_frame,
        convention=cell_convention,
        geometry=repeat_geometry(
            nodes=(
                (-0.5 * b, -0.5 * h),
                (0.5 * b, -0.5 * h),
                (-0.5 * b, 0.5 * h),
                (0.5 * b, 0.5 * h),
                (-0.5 * b, -h),
                (0.5 * b, h),
                (0.5 * b, -h),
                (-0.5 * b, h),
            ),
            edges=(
                (0, 1, "e1", "1-2"),
                (2, 3, "e1", "3-4"),
                (4, 5, "positive_diagonal", "5-6"),
                (6, 7, "negative_diagonal", "7-8"),
            ),
            repeat_vectors=((b, 0.0), (0.0, 2.0 * h)),
            boundary=(4, 6, 5, 7),
        ),
        metadata={"source": "kagome", "e1_pitch": b, "e2_pitch": h},
    )


def hexagonal_grid_cell(
    *,
    skin: ABDStiffness,
    e2_section: BeamSection,
    positive_diagonal_section: BeamSection,
    e1_half_pitch: float,
    diagonal_e2_rise: float,
    e2_member_length: float,
    e2_axial_eccentricity: float,
    diagonal_axial_eccentricity: float,
    e2_shear_eccentricity: float | None = None,
    diagonal_shear_eccentricity: float | None = None,
    negative_diagonal_section: BeamSection | None = None,
    negative_diagonal_axial_eccentricity: float | None = None,
    negative_diagonal_shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create a hexagon-shaped grid cell.

    Args:
        skin: Baseline skin stiffness.
        e2_section: Section stiffness for members running along local ``e2``.
        positive_diagonal_section: Section stiffness for the positive diagonal.
        e1_half_pitch: Nemeth's horizontal construction dimension ``a``.
        diagonal_e2_rise: Nemeth's diagonal rise ``b``.
        e2_member_length: Nemeth's vertical member length ``c``.
        e2_axial_eccentricity: Signed ``e2`` family offset for axial response.
        diagonal_axial_eccentricity: Positive-diagonal axial offset.
        e2_shear_eccentricity: Optional ``e2`` offset for in-plane shear.
        diagonal_shear_eccentricity: Optional positive-diagonal shear offset.
        negative_diagonal_section: Optional negative-diagonal section.
        negative_diagonal_axial_eccentricity: Optional negative-diagonal axial
            offset.
        negative_diagonal_shear_eccentricity: Optional negative-diagonal shear
            offset.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical hexagonal-grid unit cell.

    Raises:
        ValueError: If dimensions, eccentricities, frame, or convention
            validation fails.
    """

    a = positive_number(e1_half_pitch, name="e1_half_pitch")
    b = positive_number(diagonal_e2_rise, name="diagonal_e2_rise")
    c = positive_number(e2_member_length, name="e2_member_length")
    diagonal_length = 0.5 * float(np.hypot(a, b))
    diagonal_angle = float(np.arctan2(b, a))
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    # These dimensions follow Nemeth table 8; metadata preserves the source
    # construction dimensions.
    return CanonicalUnitCell(
        area=2.0 * a * (b + c),
        skin=skin,
        members=(
            *paired_oblique_members(
                section=positive_diagonal_section,
                opposite_section=negative_diagonal_section,
                length=diagonal_length,
                angle_rad=diagonal_angle,
                axial_eccentricity=diagonal_axial_eccentricity,
                shear_eccentricity=diagonal_shear_eccentricity,
                opposite_axial_eccentricity=negative_diagonal_axial_eccentricity,
                opposite_shear_eccentricity=negative_diagonal_shear_eccentricity,
                multiplicity=2.0,
                positive_label="positive_diagonal",
                negative_label="negative_diagonal",
            ),
            BeamMember(
                section=e2_section,
                length=c,
                angle_rad=np.pi / 2.0,
                axial_eccentricity=e2_axial_eccentricity,
                shear_eccentricity=e2_shear_eccentricity,
                label="e2",
            ),
        ),
        frame=cell_frame,
        convention=cell_convention,
        geometry=repeat_geometry(
            nodes=(
                (0.5 * a, -0.5 * (b + c)),
                (0.0, -0.5 * c),
                (-0.5 * a, -0.5 * (b + c)),
                (0.5 * a, 0.5 * (b + c)),
                (0.0, 0.5 * c),
                (-0.5 * a, 0.5 * (b + c)),
            ),
            edges=(
                (1, 0, "negative_diagonal", "2-1"),
                (1, 2, "positive_diagonal", "2-3"),
                (1, 4, "e2", "2-5"),
                (4, 3, "positive_diagonal", "5-4"),
                (4, 5, "negative_diagonal", "5-6"),
            ),
            repeat_vectors=((a, b + c), (a, -(b + c))),
        ),
        metadata={
            "source": "hexagonal_grid",
            "e1_half_pitch": a,
            "diagonal_e2_rise": b,
            "e2_member_length": c,
        },
    )


def regular_hexagonal_grid_cell(
    *,
    skin: ABDStiffness,
    member_section: BeamSection,
    side_length: float,
    axial_eccentricity: float,
    shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create the identical-member regular hexagonal-grid case.

    Args:
        skin: Baseline skin stiffness.
        member_section: Section stiffness for all grid members.
        side_length: Positive regular-hexagon side length.
        axial_eccentricity: Signed effective offset for axial response along ``+n``.
        shear_eccentricity: Optional signed effective offset for in-plane shear.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical regular hexagonal-grid unit cell.

    Raises:
        ValueError: If side length, eccentricity, frame, or convention
            validation
            fails.
    """

    p = positive_number(side_length, name="side_length")
    return hexagonal_grid_cell(
        skin=skin,
        e2_section=member_section,
        positive_diagonal_section=member_section,
        e1_half_pitch=np.sqrt(3.0) * p / 2.0,
        diagonal_e2_rise=0.5 * p,
        e2_member_length=p,
        e2_axial_eccentricity=axial_eccentricity,
        diagonal_axial_eccentricity=axial_eccentricity,
        e2_shear_eccentricity=shear_eccentricity,
        diagonal_shear_eccentricity=shear_eccentricity,
        frame=frame,
        convention=convention,
    )


def star_cell(
    *,
    skin: ABDStiffness,
    e1_section: BeamSection,
    positive_diagonal_section: BeamSection,
    e1_pitch: float,
    e2_pitch: float,
    e1_axial_eccentricity: float,
    diagonal_axial_eccentricity: float,
    e1_shear_eccentricity: float | None = None,
    diagonal_shear_eccentricity: float | None = None,
    negative_diagonal_section: BeamSection | None = None,
    negative_diagonal_axial_eccentricity: float | None = None,
    negative_diagonal_shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create an isosceles star-cell grid.

    Args:
        skin: Baseline skin stiffness.
        e1_section: Section stiffness for short members along local ``e1``.
        positive_diagonal_section: Section stiffness for positive diagonals.
        e1_pitch: Nemeth's star base dimension ``B``.
        e2_pitch: Nemeth's star height dimension ``H``.
        e1_axial_eccentricity: Signed ``e1`` family offset for axial response.
        diagonal_axial_eccentricity: Positive-diagonal axial offset.
        e1_shear_eccentricity: Optional ``e1`` offset for in-plane shear.
        diagonal_shear_eccentricity: Optional positive-diagonal shear offset.
        negative_diagonal_section: Optional negative-diagonal section.
        negative_diagonal_axial_eccentricity: Optional negative-diagonal axial
            offset.
        negative_diagonal_shear_eccentricity: Optional negative-diagonal shear
            offset.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical star-cell grid.

    Raises:
        ValueError: If dimensions, eccentricities, graph connectivity, frame,
            or convention validation fails.
    """

    b = positive_number(e1_pitch, name="e1_pitch")
    h = positive_number(e2_pitch, name="e2_pitch")
    nodes = (
        CellNode(b / 3.0, 0.0),
        CellNode(b / 2.0, h / 3.0),
        CellNode(b / 6.0, h / 3.0),
        CellNode(0.0, 2.0 * h / 3.0),
        CellNode(-b / 6.0, h / 3.0),
        CellNode(-b / 2.0, h / 3.0),
        CellNode(-b / 3.0, 0.0),
        CellNode(-b / 2.0, -h / 3.0),
        CellNode(-b / 6.0, -h / 3.0),
        CellNode(0.0, -2.0 * h / 3.0),
        CellNode(b / 6.0, -h / 3.0),
        CellNode(b / 2.0, -h / 3.0),
    )
    diagonal_2 = same_or_second(positive_diagonal_section, negative_diagonal_section)
    diagonal_2_axial = same_or_value(
        diagonal_axial_eccentricity,
        negative_diagonal_axial_eccentricity,
    )
    diagonal_2_shear = negative_diagonal_shear_eccentricity
    if (
        negative_diagonal_axial_eccentricity is None
        and negative_diagonal_shear_eccentricity is None
    ):
        diagonal_2_shear = diagonal_shear_eccentricity
    edges = (
        CellEdge(
            0,
            11,
            diagonal_2,
            diagonal_2_axial,
            shear_eccentricity=diagonal_2_shear,
            label="d2-1",
            family="negative_diagonal",
        ),
        CellEdge(
            0,
            1,
            positive_diagonal_section,
            diagonal_axial_eccentricity,
            shear_eccentricity=diagonal_shear_eccentricity,
            label="d1-1",
            family="positive_diagonal",
        ),
        CellEdge(
            2,
            1,
            e1_section,
            e1_axial_eccentricity,
            shear_eccentricity=e1_shear_eccentricity,
            label="e1-1",
            family="e1",
        ),
        CellEdge(
            2,
            3,
            diagonal_2,
            diagonal_2_axial,
            shear_eccentricity=diagonal_2_shear,
            label="d2-2",
            family="negative_diagonal",
        ),
        CellEdge(
            4,
            3,
            positive_diagonal_section,
            diagonal_axial_eccentricity,
            shear_eccentricity=diagonal_shear_eccentricity,
            label="d1-2",
            family="positive_diagonal",
        ),
        CellEdge(
            4,
            5,
            e1_section,
            e1_axial_eccentricity,
            shear_eccentricity=e1_shear_eccentricity,
            label="e1-2",
            family="e1",
        ),
        CellEdge(
            6,
            5,
            diagonal_2,
            diagonal_2_axial,
            shear_eccentricity=diagonal_2_shear,
            label="d2-3",
            family="negative_diagonal",
        ),
        CellEdge(
            6,
            7,
            positive_diagonal_section,
            diagonal_axial_eccentricity,
            shear_eccentricity=diagonal_shear_eccentricity,
            label="d1-3",
            family="positive_diagonal",
        ),
        CellEdge(
            8,
            7,
            e1_section,
            e1_axial_eccentricity,
            shear_eccentricity=e1_shear_eccentricity,
            label="e1-3",
            family="e1",
        ),
        CellEdge(
            8,
            9,
            diagonal_2,
            diagonal_2_axial,
            shear_eccentricity=diagonal_2_shear,
            label="d2-4",
            family="negative_diagonal",
        ),
        CellEdge(
            10,
            9,
            positive_diagonal_section,
            diagonal_axial_eccentricity,
            shear_eccentricity=diagonal_shear_eccentricity,
            label="d1-4",
            family="positive_diagonal",
        ),
        CellEdge(
            10,
            11,
            e1_section,
            e1_axial_eccentricity,
            shear_eccentricity=e1_shear_eccentricity,
            label="e1-4",
            family="e1",
        ),
    )
    return graph_unit_cell(
        area=4.0 * b * h / 3.0,
        skin=skin,
        nodes=nodes,
        edges=edges,
        repeat_vectors=(CellVector(b, 0.0), CellVector(0.0, 4.0 * h / 3.0)),
        boundary=tuple(range(12)),
        frame=frame,
        convention=convention,
        metadata={"source": "star_cell", "e1_pitch": b, "e2_pitch": h},
    )


def equilateral_star_cell(
    *,
    skin: ABDStiffness,
    member_section: BeamSection,
    side_length: float,
    axial_eccentricity: float,
    shear_eccentricity: float | None = None,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create the identical-member equilateral star-cell case.

    Args:
        skin: Baseline skin stiffness.
        member_section: Section stiffness for all star-cell members.
        side_length: Positive equilateral-triangle side length.
        axial_eccentricity: Signed effective offset for axial response along ``+n``.
        shear_eccentricity: Optional signed effective offset for in-plane shear.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical equilateral star-cell grid.

    Raises:
        ValueError: If side length, eccentricity, frame, or convention
            validation
            fails.
    """

    p = positive_number(side_length, name="side_length")
    return star_cell(
        skin=skin,
        e1_section=member_section,
        positive_diagonal_section=member_section,
        e1_pitch=p,
        e2_pitch=np.sqrt(3.0) * p / 2.0,
        e1_axial_eccentricity=axial_eccentricity,
        diagonal_axial_eccentricity=axial_eccentricity,
        e1_shear_eccentricity=shear_eccentricity,
        diagonal_shear_eccentricity=shear_eccentricity,
        frame=frame,
        convention=convention,
    )
