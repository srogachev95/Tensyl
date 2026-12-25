"""Shell drawings and lazy solver types."""

from importlib import import_module
from typing import TYPE_CHECKING

from tensyl.shells.assembly import Assembly, Shell

if TYPE_CHECKING:
    from tensyl.shells.analysis._progressive import Selection
    from tensyl.shells.analysis.accuracy import Accuracy, Convergence
    from tensyl.shells.analysis.capability import Capability, Point
    from tensyl.shells.analysis.continuation import EquilibriumPath, PathPoint
    from tensyl.shells.analysis.coupled_path import CoupledBuckling, StabilitySample
    from tensyl.shells.analysis.critical import CriticalSensitivity
    from tensyl.shells.analysis.cyclic import CyclicStability, CyclicTangent
    from tensyl.shells.analysis.designs import DesignSweep
    from tensyl.shells.analysis.enrichment import Enrichment
    from tensyl.shells.analysis.matrix_free import CoupledStability, CoupledTangent
    from tensyl.shells.analysis.path_stability import PathBuckling, PathSample
    from tensyl.shells.analysis.prestress import LinearBuckling
    from tensyl.shells.analysis.sensitivity import Linearization
    from tensyl.shells.analysis.spectrum import StageMode, StageStability
    from tensyl.shells.analysis.stability import BucklingResult, Mode, StabilityCheck
    from tensyl.shells.analysis.stage import Connection
    from tensyl.shells.drawing.loads import RingReaction
    from tensyl.shells.drawing.topology import Layout
    from tensyl.shells.model import Model
    from tensyl.shells.results.evidence import Evidence, Status
    from tensyl.shells.results.resolution import Resolution
    from tensyl.shells.results.solution import ShellState
    from tensyl.shells.solution import Solution
    from tensyl.shells.system.pressure import Liquid

# Loading a result type may require the optional solver dependencies.
_MODULES = {
    "Accuracy": "analysis.accuracy",
    "BucklingResult": "analysis.stability",
    "Capability": "analysis.capability",
    "Connection": "analysis.stage",
    "Convergence": "analysis.accuracy",
    "CoupledBuckling": "analysis.coupled_path",
    "CoupledStability": "analysis.matrix_free",
    "CoupledTangent": "analysis.matrix_free",
    "CriticalSensitivity": "analysis.critical",
    "CyclicStability": "analysis.cyclic",
    "CyclicTangent": "analysis.cyclic",
    "DesignSweep": "analysis.designs",
    "Enrichment": "analysis.enrichment",
    "EquilibriumPath": "analysis.continuation",
    "Evidence": "results.evidence",
    "Layout": "drawing.topology",
    "LinearBuckling": "analysis.prestress",
    "Linearization": "analysis.sensitivity",
    "Liquid": "system.pressure",
    "Mode": "analysis.stability",
    "Model": "model",
    "PathBuckling": "analysis.path_stability",
    "PathPoint": "analysis.continuation",
    "PathSample": "analysis.path_stability",
    "Point": "analysis.capability",
    "Resolution": "results.resolution",
    "RingReaction": "drawing.loads",
    "Selection": "analysis._progressive",
    "ShellState": "results.solution",
    "Solution": "solution",
    "StabilityCheck": "analysis.stability",
    "StabilitySample": "analysis.coupled_path",
    "StageMode": "analysis.spectrum",
    "StageStability": "analysis.spectrum",
    "Status": "results.evidence",
}

__all__ = [
    "Accuracy",
    "Assembly",
    "BucklingResult",
    "Capability",
    "Connection",
    "Convergence",
    "CoupledBuckling",
    "CoupledStability",
    "CoupledTangent",
    "CriticalSensitivity",
    "CyclicStability",
    "CyclicTangent",
    "DesignSweep",
    "Enrichment",
    "EquilibriumPath",
    "Evidence",
    "Layout",
    "LinearBuckling",
    "Linearization",
    "Liquid",
    "Mode",
    "Model",
    "PathBuckling",
    "PathPoint",
    "PathSample",
    "Point",
    "Resolution",
    "RingReaction",
    "Selection",
    "Shell",
    "ShellState",
    "Solution",
    "StabilityCheck",
    "StabilitySample",
    "StageMode",
    "StageStability",
    "Status",
]


def __getattr__(name: str):
    if name not in _MODULES:
        raise AttributeError(name)
    value = getattr(import_module(f"tensyl.shells.{_MODULES[name]}"), name)
    globals()[name] = value
    return value
