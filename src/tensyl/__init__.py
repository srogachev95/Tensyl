"""Fourier shells of revolution with smeared elastic walls and feature stress recovery."""

from typing import TYPE_CHECKING

from tensyl import cells, core, homogenizers, materials, sections, shells
from tensyl._version import tensyl_version
from tensyl.geometry import (
    ConicalFrustum,
    Cylinder,
    Sphere,
    SphericalCap,
)
from tensyl.geometry.meridian import CircularArc, EllipsoidalHead, Meridian, meridian
from tensyl.inspection import write_html
from tensyl.materials import (
    IsotropicMaterial,
    OrthotropicPlyMaterial,
    Ply,
    isotropic_plate,
    laminate_plate,
    layup,
)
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
from tensyl.shells.results.resolution import SpacingLimits
from tensyl.shells.results.strength import strength
from tensyl.wall import (
    Core,
    Grid,
    MissingFeature,
    Rib,
    Section,
    Sheet,
    Wall,
    WallDerivative,
    isogrid,
    orthogrid,
    sandwich,
)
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

# Keep explicit imports from the published section API working. Advertise
# builders and constitutive types through their owning modules.
if TYPE_CHECKING:
    from tensyl.cells import BeamMember as BeamMember
    from tensyl.cells import CanonicalUnitCell as CanonicalUnitCell
    from tensyl.cells import CellEdge as CellEdge
    from tensyl.cells import CellGeometry as CellGeometry
    from tensyl.cells import CellGeometryEdge as CellGeometryEdge
    from tensyl.cells import CellNode as CellNode
    from tensyl.cells import CellSegment as CellSegment
    from tensyl.cells import CellVector as CellVector
    from tensyl.cells import StiffenerFamily as StiffenerFamily
    from tensyl.cells import braced_orthogrid_cell as braced_orthogrid_cell
    from tensyl.cells import check_cell_geometry as check_cell_geometry
    from tensyl.cells import diamond_cell as diamond_cell
    from tensyl.cells import equilateral_isogrid_cell as equilateral_isogrid_cell
    from tensyl.cells import equilateral_star_cell as equilateral_star_cell
    from tensyl.cells import graph_unit_cell as graph_unit_cell
    from tensyl.cells import hexagonal_grid_cell as hexagonal_grid_cell
    from tensyl.cells import isosceles_triangle_grid_cell as isosceles_triangle_grid_cell
    from tensyl.cells import kagome_cell as kagome_cell
    from tensyl.cells import orthogrid_cell as orthogrid_cell
    from tensyl.cells import regular_hexagonal_grid_cell as regular_hexagonal_grid_cell
    from tensyl.cells import sandwich_hexagonal_core_cell as sandwich_hexagonal_core_cell
    from tensyl.cells import sandwich_orthogrid_core_cell as sandwich_orthogrid_core_cell
    from tensyl.cells import sandwich_star_core_cell as sandwich_star_core_cell
    from tensyl.cells import star_cell as star_cell
    from tensyl.cells import stiffener_family_cell as stiffener_family_cell
    from tensyl.cells import unidirectional_cell as unidirectional_cell
    from tensyl.core import DEFAULT_FRAME as DEFAULT_FRAME
    from tensyl.core import DEFAULT_STRAIN_CONVENTION as DEFAULT_STRAIN_CONVENTION
    from tensyl.core import ABDStiffness as ABDStiffness
    from tensyl.core import ABDStiffnessCoefficients as ABDStiffnessCoefficients
    from tensyl.core import Frame2D as Frame2D
    from tensyl.core import GeneralizedResultant as GeneralizedResultant
    from tensyl.core import GeneralizedStrain as GeneralizedStrain
    from tensyl.core import OrthotropicStiffnessCoefficients as OrthotropicStiffnessCoefficients
    from tensyl.core import ReducedOrthotropicProperties as ReducedOrthotropicProperties
    from tensyl.core import StiffnessSymmetryError as StiffnessSymmetryError
    from tensyl.core import StrainConvention as StrainConvention
    from tensyl.core import ThermalResultants as ThermalResultants
    from tensyl.core import generalized_resultant as generalized_resultant
    from tensyl.core import generalized_strain as generalized_strain
    from tensyl.core import shift_reference_surface as shift_reference_surface
    from tensyl.core import superpose_abd_stiffnesses as superpose_abd_stiffnesses
    from tensyl.homogenizers import EnergyHomogenizer as EnergyHomogenizer
    from tensyl.homogenizers import HomogenizationFailure as HomogenizationFailure
    from tensyl.homogenizers import HomogenizationInputError as HomogenizationInputError
    from tensyl.homogenizers import HomogenizationNumericalError as HomogenizationNumericalError
    from tensyl.homogenizers import HomogenizationResult as HomogenizationResult
    from tensyl.homogenizers import MemberLoads as MemberLoads
    from tensyl.homogenizers import ValidityContext as ValidityContext
    from tensyl.homogenizers import ValidityReport as ValidityReport
    from tensyl.homogenizers import ValidityThresholds as ValidityThresholds
    from tensyl.homogenizers import cell_thermal_resultants as cell_thermal_resultants
    from tensyl.homogenizers import member_loads as member_loads
    from tensyl.homogenizers import validity_report_for_stiffness as validity_report_for_stiffness
    from tensyl.materials import PlateLayer as PlateLayer
    from tensyl.materials import laminate_thermal_resultants as laminate_thermal_resultants
    from tensyl.sections import BeamProfile as BeamProfile
    from tensyl.sections import BeamSection as BeamSection
    from tensyl.sections import LaminatedThinWallSection as LaminatedThinWallSection
    from tensyl.sections import LaminatedWallSegment as LaminatedWallSegment
    from tensyl.sections import SectionProperties as SectionProperties
    from tensyl.sections import ThinWallSection as ThinWallSection
    from tensyl.sections import ThinWallSegment as ThinWallSegment
    from tensyl.sections import blade_section as blade_section
    from tensyl.sections import channel_section as channel_section
    from tensyl.sections import hat_section as hat_section
    from tensyl.sections import tee_section as tee_section
    from tensyl.sections import thin_wall_section as thin_wall_section
    from tensyl.sections import zee_section as zee_section
    from tensyl.shells import Model as Model
    from tensyl.shells import Solution as Solution


def __getattr__(name: str):
    if name in {"Model", "Solution"}:
        return getattr(shells, name)
    for module in (cells, core, sections, homogenizers, materials):
        if name in module.__all__:
            return getattr(module, name)
    raise AttributeError(name)


__all__ = [
    "SpacingLimits",
    "Wall",
    "Grid",
    "Sheet",
    "Rib",
    "Section",
    "Core",
    "isogrid",
    "orthogrid",
    "sandwich",
    "WallDerivative",
    "MissingFeature",
    "Accuracy",
    "Action",
    "Assembly",
    "Attachment",
    "BendingMoment",
    "Capability",
    "Case",
    "Cavity",
    "CircularArc",
    "ConicalFrustum",
    "Convergence",
    "ConvergenceError",
    "Cylinder",
    "DeltaPressure",
    "DesignVariable",
    "Edge",
    "EllipsoidalHead",
    "Evidence",
    "Fill",
    "InventoryError",
    "IsotropicMaterial",
    "Joint",
    "Land",
    "LateralForce",
    "LoadSplit",
    "MemberResponse",
    "Meridian",
    "Orthogrid",
    "OrthogridSweep",
    "OrthotropicPlyMaterial",
    "Pattern",
    "Peak",
    "Ply",
    "PreparedSection",
    "Pressure",
    "Probe",
    "Profile",
    "Ribs",
    "Ring",
    "RingLoad",
    "RingReaction",
    "SectionState",
    "SectionSweep",
    "Shell",
    "Skin",
    "SkinSweep",
    "Sphere",
    "SphericalCap",
    "Status",
    "SweepResponse",
    "Torque",
    "__version__",
    "cells",
    "core",
    "homogenizers",
    "isotropic_plate",
    "laminate_plate",
    "layup",
    "materials",
    "meridian",
    "prepare",
    "principal_stresses",
    "sections",
    "shells",
    "strength",
    "sweep",
    "von_mises",
    "write_html",
]
