"""Place a graph, a strip or independent families on the skin."""

from __future__ import annotations

from types import MappingProxyType
from typing import Any

import numpy as np

from tensyl.cells.members import (
    BeamMember,
    CanonicalUnitCell,
    CellEdge,
    CellGeometry,
    CellGeometryEdge,
    CellNode,
    CellVector,
    StiffenerFamily,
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


def cell_frame_and_convention(
    skin: ABDStiffness,
    frame: Frame2D | None,
    convention: StrainConvention | None,
) -> tuple[Frame2D, StrainConvention]:
    # Cell helpers default to the skin's frame and convention because the
    # homogenizer assumes skin and stiffeners are assembled in one local basis.
    cell_frame = skin.frame if frame is None else frame
    cell_convention = skin.convention if convention is None else convention
    return cell_frame, cell_convention


def same_or_second(first: BeamSection, second: BeamSection | None) -> BeamSection:
    return first if second is None else second


def same_or_value(first: float, second: float | None) -> float:
    return first if second is None else second


def paired_oblique_members(
    *,
    section: BeamSection,
    opposite_section: BeamSection | None,
    length: float,
    angle_rad: float,
    axial_eccentricity: float,
    shear_eccentricity: float | None,
    opposite_axial_eccentricity: float | None,
    opposite_shear_eccentricity: float | None,
    multiplicity: float = 1.0,
    positive_label: str,
    negative_label: str,
) -> tuple[BeamMember, BeamMember]:
    # Several Nemeth-style cells use mirrored oblique members. Keep the pairing
    # in one helper so opposite material/eccentricity overrides stay symmetric.
    negative_axial_eccentricity = same_or_value(
        axial_eccentricity,
        opposite_axial_eccentricity,
    )
    negative_shear_eccentricity = opposite_shear_eccentricity
    if opposite_axial_eccentricity is None and opposite_shear_eccentricity is None:
        negative_shear_eccentricity = shear_eccentricity
    return (
        BeamMember(
            section=section,
            length=length,
            angle_rad=angle_rad,
            axial_eccentricity=axial_eccentricity,
            shear_eccentricity=shear_eccentricity,
            multiplicity=multiplicity,
            label=positive_label,
        ),
        BeamMember(
            section=same_or_second(section, opposite_section),
            length=length,
            angle_rad=-angle_rad,
            axial_eccentricity=negative_axial_eccentricity,
            shear_eccentricity=negative_shear_eccentricity,
            multiplicity=multiplicity,
            label=negative_label,
        ),
    )


def repeat_geometry(
    *,
    nodes: tuple[tuple[float, float], ...],
    edges: tuple[tuple[int, int, str, str], ...],
    repeat_vectors: tuple[tuple[float, float], tuple[float, float]],
    boundary: tuple[int, ...] = (),
) -> CellGeometry:
    vector_a, vector_b = repeat_vectors
    return CellGeometry(
        nodes=tuple(CellNode(e1, e2) for e1, e2 in nodes),
        edges=tuple(
            CellGeometryEdge(start=start, end=end, family=family, label=label)
            for start, end, family, label in edges
        ),
        repeat_vectors=(CellVector(*vector_a), CellVector(*vector_b)),
        boundary=boundary,
    )


def graph_unit_cell(
    *,
    area: float,
    skin: ABDStiffness,
    nodes: tuple[CellNode, ...],
    edges: tuple[CellEdge, ...],
    repeat_vectors: tuple[CellVector, CellVector] | None = None,
    boundary: tuple[int, ...] = (),
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
    metadata: dict[str, Any] | MappingProxyType[str, Any] | None = None,
) -> CanonicalUnitCell:
    """Build a repeating cell from local node coordinates and beam edges.

    Node coordinates are local tangent-plane coordinates in the same length
    unit used by ``area``.

    Args:
        area: Positive repeated-cell area.
        skin: Baseline skin stiffness.
        nodes: Graph nodes in local tangent-plane coordinates.
        edges: Beam edges connecting nodes by index.
        repeat_vectors: Optional pair of independent pattern translations. When
            provided, Tensyl retains drawable geometry on the returned cell.
        boundary: Optional ordered node indices for the cell perimeter.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.
        metadata: Optional metadata merged into the cell provenance.

    Returns:
        Repeating cell with each graph edge converted to a member.

    Raises:
        ValueError: If the graph is underspecified, an edge index is invalid,
            an edge has zero length, or the resulting cell is incompatible with
            the skin.
    """

    node_tuple = tuple(nodes)
    if len(node_tuple) < 2:
        msg = "graph_unit_cell requires at least two nodes."
        raise ValueError(msg)
    members: list[BeamMember] = []
    for edge in tuple(edges):
        if edge.start < 0 or edge.start >= len(node_tuple):
            msg = f"edge start index {edge.start} is out of range."
            raise ValueError(msg)
        if edge.end < 0 or edge.end >= len(node_tuple):
            msg = f"edge end index {edge.end} is out of range."
            raise ValueError(msg)
        if edge.start == edge.end:
            msg = "edge start and end nodes must be distinct."
            raise ValueError(msg)
        start = node_tuple[edge.start]
        end = node_tuple[edge.end]
        dx = end.e1 - start.e1
        dy = end.e2 - start.e2
        length = float(np.hypot(dx, dy))
        members.append(
            BeamMember(
                section=edge.section,
                length=length,
                angle_rad=float(np.arctan2(dy, dx)),
                axial_eccentricity=edge.axial_eccentricity,
                shear_eccentricity=edge.shear_eccentricity,
                multiplicity=edge.multiplicity,
                label=edge.label or edge.family or "member",
            )
        )
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    cell_metadata = {"source": "graph_unit_cell"}
    if metadata is not None:
        cell_metadata.update(metadata)
    geometry = None
    if repeat_vectors is not None:
        geometry = CellGeometry(
            nodes=node_tuple,
            edges=tuple(
                CellGeometryEdge(
                    start=edge.start,
                    end=edge.end,
                    family=edge.family or edge.label or "member",
                    label=edge.label,
                )
                for edge in edges
            ),
            repeat_vectors=repeat_vectors,
            boundary=boundary,
        )
    return CanonicalUnitCell(
        area=area,
        skin=skin,
        members=tuple(members),
        frame=cell_frame,
        convention=cell_convention,
        geometry=geometry,
        metadata=cell_metadata,
    )


def unidirectional_cell(
    *,
    skin: ABDStiffness,
    member_section: BeamSection,
    spacing: float,
    axial_eccentricity: float,
    shear_eccentricity: float | None = None,
    angle_rad: float = 0.0,
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
    label: str = "unidirectional",
) -> CanonicalUnitCell:
    """Create a repeating strip with one family of parallel stiffeners.

    Args:
        skin: Baseline skin stiffness.
        member_section: Section stiffness for the repeated family.
        spacing: Positive pitch normal to the family direction.
        axial_eccentricity: Signed effective offset for axial response along ``+n``.
        shear_eccentricity: Optional signed effective offset for in-plane shear.
        angle_rad: Family angle measured from local ``e1``.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.
        label: Source label stored in metadata.

    Returns:
        Canonical unit cell with one representative member.

    Raises:
        ValueError: If spacing, angle, eccentricity, frame, or convention
            validation fails.
    """

    d = positive_number(spacing, name="spacing")
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    # A unit-length strip gives length / area = 1 / spacing, matching the
    # continuous family density used by the direct calculation.
    member = BeamMember(
        section=member_section,
        length=1.0,
        angle_rad=angle_rad,
        axial_eccentricity=axial_eccentricity,
        shear_eccentricity=shear_eccentricity,
        label="stiffener",
    )
    angle = member.angle_rad
    direction = (float(np.cos(angle)), float(np.sin(angle)))
    normal = (-d * direction[1], d * direction[0])
    return CanonicalUnitCell(
        area=d,
        skin=skin,
        members=(member,),
        frame=cell_frame,
        convention=cell_convention,
        geometry=repeat_geometry(
            nodes=((0.0, 0.0), direction),
            edges=((0, 1, "member", "member"),),
            repeat_vectors=(direction, normal),
        ),
        metadata={"source": label, "spacing": d},
    )


def stiffener_family_cell(
    *,
    skin: ABDStiffness,
    families: tuple[StiffenerFamily, ...],
    frame: Frame2D | None = None,
    convention: StrainConvention | None = None,
) -> CanonicalUnitCell:
    """Create a cell from repeating families of parallel stiffeners.

    Use this when the stiffeners are best described family by family, each with
    its own spacing and angle, rather than as a drawn repeat cell. The families
    need not share a common repeat box: each one contributes a member length of
    ``multiplicity / spacing`` per unit panel area, which is all the
    homogenizer needs. The returned cell therefore has unit area and no
    drawable geometry.

    Args:
        skin: Baseline skin stiffness.
        families: One or more repeating stiffener families.
        frame: Optional cell frame. Defaults to ``skin.frame``.
        convention: Optional strain convention. Defaults to
            ``skin.convention``.

    Returns:
        Canonical unit cell with one member per family, ready for
        ``EnergyHomogenizer``.

    Raises:
        ValueError: If no families are supplied, or frame or convention
            validation fails.
    """

    family_tuple = tuple(families)
    if not family_tuple:
        msg = "stiffener_family_cell requires at least one stiffener family."
        raise ValueError(msg)
    cell_frame, cell_convention = cell_frame_and_convention(skin, frame, convention)
    # With unit area, a member of length 1 / spacing gives exactly the family's
    # length per unit panel area; multiplicity carries through unchanged.
    members = tuple(
        BeamMember(
            section=family.section,
            length=1.0 / family.spacing,
            angle_rad=family.angle_rad,
            axial_eccentricity=family.axial_eccentricity,
            shear_eccentricity=family.shear_eccentricity,
            multiplicity=family.multiplicity,
            label=family.label or f"family_{index}",
        )
        for index, family in enumerate(family_tuple)
    )
    return CanonicalUnitCell(
        area=1.0,
        skin=skin,
        members=members,
        frame=cell_frame,
        convention=cell_convention,
        family_pitches=tuple(f.spacing for f in family_tuple),
        metadata={
            "source": "stiffener_family_cell",
            "family_count": len(family_tuple),
            "spacings": tuple(family.spacing for family in family_tuple),
        },
    )
