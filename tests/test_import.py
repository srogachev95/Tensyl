from __future__ import annotations

import importlib.util

import pytest

import tensyl


def test_package_exposes_version() -> None:
    assert isinstance(tensyl.__version__, str)
    assert tensyl.__version__


def test_public_package_imports_remain_available() -> None:
    from tensyl import (
        ABDStiffness,
        ABDStiffnessCoefficients,
        OrthotropicStiffnessCoefficients,
        ReducedOrthotropicProperties,
        isotropic_plate,
    )
    from tensyl.cells import CanonicalUnitCell
    from tensyl.homogenizers import EnergyHomogenizer, HomogenizationNumericalError
    from tensyl.materials import IsotropicMaterial
    from tensyl.sections import BeamSection, ThinWallSegment, blade_section

    assert BeamSection
    assert ThinWallSegment
    assert blade_section
    assert CanonicalUnitCell
    assert EnergyHomogenizer
    assert HomogenizationNumericalError
    assert IsotropicMaterial
    assert ABDStiffness
    assert ABDStiffnessCoefficients
    assert OrthotropicStiffnessCoefficients
    assert ReducedOrthotropicProperties
    assert isotropic_plate


def test_top_level_compatibility_shims_are_not_packaged() -> None:
    assert importlib.util.find_spec("tensyl.constitutive") is None
    assert importlib.util.find_spec("tensyl.conventions") is None
    assert importlib.util.find_spec("tensyl.laminates") is None
    assert importlib.util.find_spec("tensyl.rotations") is None
    assert importlib.util.find_spec("tensyl.typing") is None


def test_unused_protocol_aliases_are_gone() -> None:
    for module_name in ("tensyl", "tensyl.core"):
        module = importlib.import_module(module_name)
        for name in ("ConstitutiveModel", "LinearModel"):
            assert not hasattr(module, name)


def test_validity_types_live_in_core() -> None:
    from tensyl.core import (
        ValidityContext,
        ValidityReport,
        ValidityThresholds,
        validity_report_for_stiffness,
    )
    from tensyl.homogenizers import ValidityReport as HomogenizerValidityReport

    assert ValidityReport.__module__ == "tensyl.core.validity"
    assert HomogenizerValidityReport is ValidityReport
    assert ValidityContext.__module__ == ValidityThresholds.__module__ == "tensyl.core.validity"
    assert validity_report_for_stiffness.__module__ == "tensyl.core.validity_checks"


def test_section_names_are_available_by_module_and_explicit_import():
    for module, names in (
        (tensyl.core, ["ABDStiffness", "ReducedOrthotropicProperties", "Frame2D"]),
        (tensyl.homogenizers, ["EnergyHomogenizer", "member_loads"]),
        (tensyl.cells, tensyl.cells.__all__),
        (tensyl.sections, tensyl.sections.__all__),
    ):
        for name in names:
            assert name not in tensyl.__all__
            assert getattr(tensyl, name) is getattr(module, name)


def test_public_shell_types_resolve():
    pytest.importorskip("numba")
    for name in tensyl.shells.__all__:
        assert getattr(tensyl.shells, name).__name__ == name
    assert tensyl.Model is tensyl.shells.Model
    assert tensyl.Solution is tensyl.shells.Solution
