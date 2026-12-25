"""Fourier shells of revolution with smeared elastic walls and feature stress recovery."""

from typing import TYPE_CHECKING

from tensyl import shells as shells
from tensyl._version import tensyl_version
from tensyl.cells import (
    BeamMember,
    CanonicalUnitCell,
    CellEdge,
    CellGeometry,
    CellGeometryEdge,
    CellNode,
    CellSegment,
    CellVector,
    StiffenerFamily,
    braced_orthogrid_cell,
    check_cell_geometry,
    diamond_cell,
    equilateral_isogrid_cell,
    equilateral_star_cell,
    graph_unit_cell,
    hexagonal_grid_cell,
    isosceles_triangle_grid_cell,
    kagome_cell,
    orthogrid_cell,
    regular_hexagonal_grid_cell,
    sandwich_hexagonal_core_cell,
    sandwich_orthogrid_core_cell,
    sandwich_star_core_cell,
    star_cell,
    stiffener_family_cell,
    unidirectional_cell,
)
from tensyl.core.constitutive import (
    ABDStiffness,
    ABDStiffnessCoefficients,
    OrthotropicStiffnessCoefficients,
    ReducedOrthotropicProperties,
    StiffnessSymmetryError,
    shift_reference_surface,
    superpose_abd_stiffnesses,
)
from tensyl.core.conventions import (
    DEFAULT_FRAME,
    DEFAULT_STRAIN_CONVENTION,
    Frame2D,
    StrainConvention,
)
from tensyl.core.thermal import ThermalResultants
from tensyl.core.typing import (
    GeneralizedResultant,
    GeneralizedStrain,
    generalized_resultant,
    generalized_strain,
)
from tensyl.geometry import (
    ConicalFrustum,
    Cylinder,
    Sphere,
    SphericalCap,
)
from tensyl.geometry.meridian import CircularArc, EllipsoidalHead, Meridian, meridian
from tensyl.homogenizers import (
    EnergyHomogenizer,
    HomogenizationFailure,
    HomogenizationInputError,
    HomogenizationNumericalError,
    HomogenizationResult,
    MemberLoads,
    ValidityContext,
    ValidityReport,
    ValidityThresholds,
    member_loads,
    validity_report_for_stiffness,
)
from tensyl.homogenizers.thermal import cell_thermal_resultants
from tensyl.inspection import write_html
from tensyl.materials import (
    IsotropicMaterial,
    OrthotropicPlyMaterial,
    Ply,
    isotropic_plate,
    laminate_plate,
    layup,
)
from tensyl.materials.laminates import PlateLayer
from tensyl.materials.thermal import laminate_thermal_resultants
from tensyl.sections import (
    BeamProfile,
    BeamSection,
    SectionProperties,
    ThinWallSection,
    ThinWallSegment,
    blade_section,
    channel_section,
    hat_section,
    tee_section,
    thin_wall_section,
    zee_section,
)
from tensyl.sections.laminated import LaminatedThinWallSection, LaminatedWallSegment
from tensyl.shells import Assembly, Shell
from tensyl.shells.analysis.accuracy import Accuracy, Convergence
from tensyl.shells.analysis.capability import Capability, DeltaPressure
from tensyl.shells.analysis.variable import DesignVariable
from tensyl.shells.drawing.fluids import Fill, InventoryError, Pressure, Profile
from tensyl.shells.drawing.lands import Land, Pattern
from tensyl.shells.drawing.loads import (
    BendingMoment,
    Case,
    ConvergenceError,
    Edge,
    Joint,
    LateralForce,
    RingLoad,
    RingReaction,
    Torque,
)
from tensyl.shells.drawing.topology import Action, Attachment, Cavity, Ring
from tensyl.shells.results.evidence import Evidence, Status
from tensyl.shells.results.probe import Peak, Probe
from tensyl.shells.results.strength import strength
from tensyl.walls import (
    LoadSplit,
    MemberResponse,
    Orthogrid,
    PreparedSection,
    Ribs,
    SectionState,
    Skin,
    prepare,
)
from tensyl.walls.population import SectionSweep, SkinSweep
from tensyl.walls.state import principal_stresses, von_mises
from tensyl.walls.sweep import OrthogridSweep, SweepResponse
from tensyl.workflows import sweep

__version__ = tensyl_version()

if TYPE_CHECKING:
    from tensyl.shells import Model as Model
    from tensyl.shells import Solution as Solution


def __getattr__(name: str):
    if name in {"Model", "Solution"}:
        return getattr(shells, name)
    raise AttributeError(name)


__all__ = [
    "DesignVariable",
    "Land",
    "Pattern",
    "Accuracy",
    "Convergence",
    "Evidence",
    "Status",
    "write_html",
    "SkinSweep",
    "SectionSweep",
    "Peak",
    "Probe",
    "strength",
    "PlateLayer",
    "principal_stresses",
    "von_mises",
    "BendingMoment",
    "LateralForce",
    "Torque",
    "Joint",
    "RingLoad",
    "RingReaction",
    "ConvergenceError",
    "Case",
    "Pressure",
    "Profile",
    "Capability",
    "DeltaPressure",
    "Fill",
    "InventoryError",
    "Edge",
    "Assembly",
    "Attachment",
    "Action",
    "Ring",
    "Cavity",
    "Shell",
    "CircularArc",
    "EllipsoidalHead",
    "Meridian",
    "meridian",
    "OrthogridSweep",
    "SweepResponse",
    "Skin",
    "Ribs",
    "Orthogrid",
    "LoadSplit",
    "MemberResponse",
    "SectionState",
    "PreparedSection",
    "prepare",
    "cell_thermal_resultants",
    "laminate_thermal_resultants",
    "ThermalResultants",
    "sweep",
    "LaminatedThinWallSection",
    "LaminatedWallSegment",
    "MemberLoads",
    "member_loads",
    "StiffnessSymmetryError",
    "DEFAULT_FRAME",
    "DEFAULT_STRAIN_CONVENTION",
    "BeamMember",
    "BeamProfile",
    "BeamSection",
    "CanonicalUnitCell",
    "CellEdge",
    "CellGeometry",
    "CellGeometryEdge",
    "CellNode",
    "CellSegment",
    "CellVector",
    "ConicalFrustum",
    "Cylinder",
    "EnergyHomogenizer",
    "Frame2D",
    "GeneralizedResultant",
    "GeneralizedStrain",
    "HomogenizationFailure",
    "HomogenizationInputError",
    "HomogenizationNumericalError",
    "HomogenizationResult",
    "IsotropicMaterial",
    "ABDStiffness",
    "ABDStiffnessCoefficients",
    "OrthotropicStiffnessCoefficients",
    "OrthotropicPlyMaterial",
    "Ply",
    "ReducedOrthotropicProperties",
    "Sphere",
    "SphericalCap",
    "SectionProperties",
    "StiffenerFamily",
    "StrainConvention",
    "ThinWallSection",
    "ThinWallSegment",
    "ValidityContext",
    "ValidityReport",
    "ValidityThresholds",
    "__version__",
    "blade_section",
    "braced_orthogrid_cell",
    "check_cell_geometry",
    "diamond_cell",
    "channel_section",
    "equilateral_isogrid_cell",
    "equilateral_star_cell",
    "generalized_resultant",
    "generalized_strain",
    "graph_unit_cell",
    "hat_section",
    "hexagonal_grid_cell",
    "isotropic_plate",
    "isosceles_triangle_grid_cell",
    "kagome_cell",
    "laminate_plate",
    "layup",
    "orthogrid_cell",
    "regular_hexagonal_grid_cell",
    "sandwich_hexagonal_core_cell",
    "sandwich_orthogrid_core_cell",
    "sandwich_star_core_cell",
    "shift_reference_surface",
    "star_cell",
    "stiffener_family_cell",
    "superpose_abd_stiffnesses",
    "tee_section",
    "thin_wall_section",
    "unidirectional_cell",
    "validity_report_for_stiffness",
    "zee_section",
]
