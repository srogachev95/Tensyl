"""Beam members, repeat geometry and normal pitches."""

from __future__ import annotations

from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Any

import numpy as np

from tensyl.core._validation import finite_number, positive_number
from tensyl.core.constitutive import (
    ABDStiffness,
)
from tensyl.core.conventions import (
    DEFAULT_FRAME,
    DEFAULT_STRAIN_CONVENTION,
    Frame2D,
    StrainConvention,
)
from tensyl.sections.beam import BeamSection


@dataclass(frozen=True, slots=True)
class BeamMember:
    """A straight stiffener member in a local tangent-plane unit cell.

    ``angle_rad`` is measured from local ``e1`` toward ``e2``. Both offset
    inputs are signed from the reference surface along ``+n``. Most homogeneous
    members need only ``axial_eccentricity``; when ``shear_eccentricity`` is
    omitted, Tensyl uses the axial value for both effects.

    Attributes:
        section: Centroidal beam stiffness for the member.
        length: Positive member length inside the repeated cell.
        angle_rad: Member angle measured from local ``e1`` toward ``e2``.
        axial_eccentricity: Signed effective offset for axial response along ``+n``.
        shear_eccentricity: Optional signed effective offset for in-plane shear
            response.
            Defaults to ``axial_eccentricity``.
        multiplicity: Positive count or density multiplier for identical
            members represented by this object.
        label: Optional member label for diagnostics and metadata.
    """

    section: BeamSection
    length: float
    angle_rad: float
    axial_eccentricity: float
    multiplicity: float = 1.0
    label: str = ""
    shear_eccentricity: float | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "length", positive_number(self.length, name="length"))
        object.__setattr__(self, "angle_rad", finite_number(self.angle_rad, name="angle_rad"))
        axial = finite_number(self.axial_eccentricity, name="axial_eccentricity")
        shear = (
            axial
            if self.shear_eccentricity is None
            else finite_number(
                self.shear_eccentricity,
                name="shear_eccentricity",
            )
        )
        object.__setattr__(self, "axial_eccentricity", axial)
        object.__setattr__(self, "shear_eccentricity", shear)
        object.__setattr__(
            self, "multiplicity", positive_number(self.multiplicity, name="multiplicity")
        )


@dataclass(frozen=True, slots=True)
class CellNode:
    """A node in a local tangent-plane graph cell.

    Attributes:
        e1: Node coordinate along local ``e1``.
        e2: Node coordinate along local ``e2``.
        label: Optional node label for caller provenance.
    """

    e1: float
    e2: float
    label: str = ""

    def __post_init__(self) -> None:
        object.__setattr__(self, "e1", finite_number(self.e1, name="e1"))
        object.__setattr__(self, "e2", finite_number(self.e2, name="e2"))


@dataclass(frozen=True, slots=True)
class CellVector:
    """A translation that moves one cell drawing to the next repeat.

    Attributes:
        e1: Vector component along local ``e1``.
        e2: Vector component along local ``e2``.
    """

    e1: float
    e2: float

    def __post_init__(self) -> None:
        object.__setattr__(self, "e1", finite_number(self.e1, name="e1"))
        object.__setattr__(self, "e2", finite_number(self.e2, name="e2"))


@dataclass(frozen=True, slots=True)
class CellGeometryEdge:
    """A line between two nodes in a cell drawing.

    Attributes:
        start: Index of the start node.
        end: Index of the end node.
        family: Stable member-family identifier used for grouping or styling.
        label: Optional source member label.
    """

    start: int
    end: int
    family: str
    label: str = ""

    def __post_init__(self) -> None:
        if not self.family:
            msg = "CellGeometryEdge family must be nonempty."
            raise ValueError(msg)


@dataclass(frozen=True, slots=True)
class CellSegment:
    """One drawable line returned by ``CellGeometry.segments``.

    Attributes:
        start_e1: Start coordinate along local ``e1``.
        start_e2: Start coordinate along local ``e2``.
        end_e1: End coordinate along local ``e1``.
        end_e2: End coordinate along local ``e2``.
        family: Stable member-family identifier.
        label: Optional source member label.
    """

    start_e1: float
    start_e2: float
    end_e1: float
    end_e2: float
    family: str
    label: str = ""


@dataclass(frozen=True, slots=True)
class CellGeometry:
    """Coordinates and connections used to draw and repeat a unit cell.

    Geometry is separate from the ``members`` list used in the stiffness
    calculation. A drawing may show a shared boundary member twice, while the
    calculation counts only the amount that belongs to one repeat area.

    Attributes:
        nodes: Cell nodes in local tangent-plane coordinates.
        edges: Drawable edges between nodes.
        repeat_vectors: Two independent translations that tile the pattern.
        boundary: Optional ordered node indices around the basic-cell outline.
            The outline is a drawing aid, not a beam family.
    """

    nodes: tuple[CellNode, ...]
    edges: tuple[CellGeometryEdge, ...]
    repeat_vectors: tuple[CellVector, CellVector]
    boundary: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        nodes = tuple(self.nodes)
        edges = tuple(self.edges)
        repeat_vectors = tuple(self.repeat_vectors)
        boundary = tuple(self.boundary)
        if len(nodes) < 2:
            msg = "CellGeometry requires at least two nodes."
            raise ValueError(msg)
        if not edges:
            msg = "CellGeometry requires at least one edge."
            raise ValueError(msg)
        if len(repeat_vectors) != 2:
            msg = "CellGeometry requires exactly two repeat vectors."
            raise ValueError(msg)
        for edge in edges:
            if edge.start < 0 or edge.start >= len(nodes):
                msg = f"geometry edge start index {edge.start} is out of range."
                raise ValueError(msg)
            if edge.end < 0 or edge.end >= len(nodes):
                msg = f"geometry edge end index {edge.end} is out of range."
                raise ValueError(msg)
            if edge.start == edge.end:
                msg = "geometry edge start and end nodes must be distinct."
                raise ValueError(msg)
        for index in boundary:
            if index < 0 or index >= len(nodes):
                msg = f"geometry boundary index {index} is out of range."
                raise ValueError(msg)
        a, b = repeat_vectors
        determinant = a.e1 * b.e2 - a.e2 * b.e1
        if determinant == 0.0:
            msg = "CellGeometry repeat vectors must be linearly independent."
            raise ValueError(msg)
        object.__setattr__(self, "nodes", nodes)
        object.__setattr__(self, "edges", edges)
        object.__setattr__(self, "repeat_vectors", repeat_vectors)
        object.__setattr__(self, "boundary", boundary)

    @property
    def repeat_area(self) -> float:
        """Return the positive area spanned by the two repeat vectors."""

        a, b = self.repeat_vectors
        return abs(a.e1 * b.e2 - a.e2 * b.e1)

    def segments(self, *, repeat_a: int = 1, repeat_b: int = 1) -> tuple[CellSegment, ...]:
        """Return drawable segments for one cell or a rectangular repeat block.

        Args:
            repeat_a: Positive number of repeats along the first repeat vector.
            repeat_b: Positive number of repeats along the second repeat vector.

        Returns:
            Immutable line segments with member-family metadata.

        Raises:
            ValueError: If either repeat count is not a positive integer.
        """

        if isinstance(repeat_a, bool) or not isinstance(repeat_a, int) or repeat_a <= 0:
            msg = "repeat_a must be a positive integer."
            raise ValueError(msg)
        if isinstance(repeat_b, bool) or not isinstance(repeat_b, int) or repeat_b <= 0:
            msg = "repeat_b must be a positive integer."
            raise ValueError(msg)
        vector_a, vector_b = self.repeat_vectors
        segments: list[CellSegment] = []
        for index_a in range(repeat_a):
            for index_b in range(repeat_b):
                offset_e1 = index_a * vector_a.e1 + index_b * vector_b.e1
                offset_e2 = index_a * vector_a.e2 + index_b * vector_b.e2
                for edge in self.edges:
                    start = self.nodes[edge.start]
                    end = self.nodes[edge.end]
                    segments.append(
                        CellSegment(
                            start_e1=start.e1 + offset_e1,
                            start_e2=start.e2 + offset_e2,
                            end_e1=end.e1 + offset_e1,
                            end_e2=end.e2 + offset_e2,
                            family=edge.family,
                            label=edge.label,
                        )
                    )
        return tuple(segments)


@dataclass(frozen=True, slots=True)
class CellEdge:
    """A stiffener between two nodes in a custom graph cell.

    Attributes:
        start: Index of the start node in the node tuple.
        end: Index of the end node in the node tuple.
        section: Centroidal beam stiffness for the edge.
        axial_eccentricity: Signed effective offset for axial response along
            ``+n``.
        shear_eccentricity: Optional signed effective offset for in-plane shear
            response.
        multiplicity: Positive count or density multiplier.
        label: Optional edge label for diagnostics and metadata.
        family: Optional stable family name retained in drawable geometry.
    """

    start: int
    end: int
    section: BeamSection
    axial_eccentricity: float
    multiplicity: float = 1.0
    label: str = ""
    shear_eccentricity: float | None = None
    family: str = ""

    def __post_init__(self) -> None:
        axial = finite_number(self.axial_eccentricity, name="axial_eccentricity")
        shear = (
            axial
            if self.shear_eccentricity is None
            else finite_number(
                self.shear_eccentricity,
                name="shear_eccentricity",
            )
        )
        object.__setattr__(self, "axial_eccentricity", axial)
        object.__setattr__(self, "shear_eccentricity", shear)
        object.__setattr__(
            self, "multiplicity", positive_number(self.multiplicity, name="multiplicity")
        )


@dataclass(frozen=True, slots=True)
class CanonicalUnitCell:
    """A complete repeating cell ready for tangent-plane homogenization.

    ``area`` is the repeated tangent-plane area represented by ``members``.
    The cell frame and strain convention must match the skin ABD stiffness.

    Attributes:
        area: Positive repeated tangent-plane area.
        skin: Baseline skin stiffness for the cell.
        members: One or more straight beam members in the local tangent plane.
        frame: Local frame shared by the skin and members.
        convention: Generalized strain convention shared by the skin and cell.
        geometry: Optional coordinates and repeat vectors for drawing the cell.
        metadata: Read-only cell provenance.
    """

    area: float
    skin: ABDStiffness
    members: tuple[BeamMember, ...]
    frame: Frame2D = DEFAULT_FRAME
    convention: StrainConvention = DEFAULT_STRAIN_CONVENTION
    geometry: CellGeometry | None = None
    metadata: dict[str, Any] | MappingProxyType[str, Any] = field(default_factory=dict)
    family_pitches: tuple[float, ...] = ()

    @property
    def pitch(self) -> float | None:
        """Largest cell repeat or normal pitch used for scale separation."""
        if self.family_pitches:
            return max(self.family_pitches)
        if self.geometry is None:
            return None
        return max(float(np.hypot(v.e1, v.e2)) for v in self.geometry.repeat_vectors)

    @property
    def families(self) -> tuple[StiffenerFamily, ...]:
        """Reconstruct each independent family from its pitch and resolved beam."""
        if not self.family_pitches:
            return ()
        return tuple(
            StiffenerFamily(
                m.section,
                p,
                m.angle_rad,
                m.axial_eccentricity,
                m.multiplicity,
                m.label,
                m.shear_eccentricity,
            )
            for m, p in zip(self.members, self.family_pitches, strict=True)
        )

    def __post_init__(self) -> None:
        object.__setattr__(self, "area", positive_number(self.area, name="area"))
        members = tuple(self.members)
        pitches = tuple(positive_number(p, name="family pitch") for p in self.family_pitches)
        if pitches and (
            len(pitches) != len(members)
            or self.geometry is not None
            or any(
                not np.isclose(p * m.length, self.area, rtol=1e-12, atol=0)
                for p, m in zip(pitches, members, strict=True)
            )
        ):
            raise ValueError("Supply one consistent pitch per independent family.")
        object.__setattr__(self, "family_pitches", pitches)
        if not members:
            msg = "CanonicalUnitCell requires at least one beam member."
            raise ValueError(msg)
        if not self.skin.frame.is_close(self.frame):
            msg = "cell frame must match the skin frame."
            raise ValueError(msg)
        if self.skin.convention != self.convention:
            msg = "cell convention must match the skin convention."
            raise ValueError(msg)
        if self.geometry is not None and not np.isclose(
            self.geometry.repeat_area,
            self.area,
            rtol=1.0e-12,
            atol=0.0,
        ):
            msg = "cell geometry repeat area must match the homogenization cell area."
            raise ValueError(msg)
        object.__setattr__(self, "members", members)
        object.__setattr__(self, "metadata", MappingProxyType(dict(self.metadata)))


@dataclass(frozen=True, slots=True)
class StiffenerFamily:
    """A repeating family of parallel stiffeners for ``stiffener_family_cell``.

    ``spacing`` is the family pitch normal to the member direction.
    Eccentricities use the same signed ``+n`` convention as ``BeamMember``.

    Attributes:
        section: Centroidal beam stiffness for the family.
        spacing: Positive family pitch normal to the member direction.
        angle_rad: Family angle measured from local ``e1`` toward ``e2``.
        axial_eccentricity: Signed effective offset for axial response along
            ``+n``.
        shear_eccentricity: Optional signed effective offset for in-plane shear
            response.
        multiplicity: Positive family multiplier.
        label: Optional family label for diagnostics and metadata.
    """

    section: BeamSection
    spacing: float
    angle_rad: float
    axial_eccentricity: float
    multiplicity: float = 1.0
    label: str = ""
    shear_eccentricity: float | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "spacing", positive_number(self.spacing, name="spacing"))
        object.__setattr__(self, "angle_rad", finite_number(self.angle_rad, name="angle_rad"))
        axial = finite_number(self.axial_eccentricity, name="axial_eccentricity")
        shear = (
            axial
            if self.shear_eccentricity is None
            else finite_number(
                self.shear_eccentricity,
                name="shear_eccentricity",
            )
        )
        object.__setattr__(self, "axial_eccentricity", axial)
        object.__setattr__(self, "shear_eccentricity", shear)
        object.__setattr__(
            self, "multiplicity", positive_number(self.multiplicity, name="multiplicity")
        )
