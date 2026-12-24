from __future__ import annotations

import numpy as np
import pytest

from tensyl import (
    ABDStiffness,
    ABDStiffnessCoefficients,
    GeneralizedResultant,
    GeneralizedStrain,
    HomogenizationResult,
    IsotropicMaterial,
    OrthotropicPlyMaterial,
    OrthotropicStiffnessCoefficients,
    Ply,
    ReducedOrthotropicProperties,
    ValidityReport,
    generalized_strain,
    isotropic_plate,
    laminate_plate,
)
from tensyl.verification import assert_hyperelastic_consistency


def _stiffness() -> ABDStiffness:
    A = np.diag([10.0, 12.0, 3.0])
    B = np.diag([1.0, 2.0, 0.5])
    D = np.diag([5.0, 6.0, 1.5])
    As = np.diag([4.0, 4.5])
    return ABDStiffness(A=A, B=B, D=D, As=As)


def test_abd_stiffness_assembles_expected_tangent() -> None:
    stiffness = _stiffness()

    assert stiffness.C8.shape == (8, 8)
    np.testing.assert_allclose(stiffness.C8[0:3, 0:3], stiffness.A)
    np.testing.assert_allclose(stiffness.C8[0:3, 3:6], stiffness.B)
    np.testing.assert_allclose(stiffness.C8[3:6, 0:3], stiffness.B)
    np.testing.assert_allclose(stiffness.C8[6:8, 6:8], stiffness.As)
    np.testing.assert_allclose(stiffness.C8, stiffness.C8.T)
    assert stiffness.A.base is stiffness.C8


def test_abd_stiffness_energy_resultants_and_tangent_are_consistent() -> None:
    stiffness = _stiffness()
    eta = generalized_strain(np.array([0.01, -0.02, 0.03, 0.004, -0.003, 0.002, 0.05, -0.04]))

    resultants = stiffness.resultants(eta)
    eta_array = np.asarray(eta)
    resultant_array = np.asarray(resultants)

    assert isinstance(eta, np.ndarray)
    assert isinstance(resultants, np.ndarray)
    np.testing.assert_allclose(resultant_array, stiffness.constant_tangent @ eta_array)
    np.testing.assert_allclose(resultant_array, stiffness.tangent(eta) @ eta_array)
    assert stiffness.energy(eta) == pytest.approx(0.5 * float(eta_array @ resultant_array))
    assert_hyperelastic_consistency(stiffness, eta)


def test_generalized_vector_constructors_are_public_boundary_types() -> None:
    eta = generalized_strain(np.zeros(8))
    resultant = stiffness_resultant = _stiffness().resultants(eta)

    assert GeneralizedStrain(eta) is eta
    assert GeneralizedResultant(resultant) is stiffness_resultant
    assert np.asarray(eta).flags.writeable is False
    assert np.asarray(resultant).flags.writeable is False


def test_abd_stiffness_is_hashable_and_readonly() -> None:
    stiffness = _stiffness()

    assert hash(stiffness) == hash(_stiffness())
    with pytest.raises(ValueError, match="assignment destination is read-only"):
        stiffness.C8[0, 0] = 99.0
    with pytest.raises(ValueError, match="assignment destination is read-only"):
        stiffness.A[0, 0] = 99.0


def test_abd_stiffness_equality_compares_values_not_identity() -> None:
    first = _stiffness()
    same = _stiffness()
    stiffer = ABDStiffness(A=2.0 * first.A, B=first.B, D=first.D, As=first.As)

    assert first == same
    assert first != stiffer
    assert hash(first) == hash(same)


def test_signed_zero_does_not_split_equal_stiffness_hashes() -> None:
    positive = _stiffness()
    negative_zero_b = ABDStiffness(
        A=positive.A,
        B=np.where(positive.B == 0.0, -0.0, positive.B),
        D=positive.D,
        As=positive.As,
    )

    assert negative_zero_b == positive
    assert hash(negative_zero_b) == hash(positive)


def test_equal_abd_stiffnesses_work_as_dictionary_keys() -> None:
    cache = {_stiffness(): "cached"}

    assert cache[_stiffness()] == "cached"


def test_abd_stiffness_validity_must_be_a_validity_report() -> None:
    stiffness = _stiffness()

    with pytest.raises(TypeError, match="ValidityReport"):
        ABDStiffness(
            A=stiffness.A,
            B=stiffness.B,
            D=stiffness.D,
            As=stiffness.As,
            validity="looks fine",  # ty: ignore[invalid-argument-type]
        )


def test_abd_stiffness_rejects_bad_shapes_and_nonsymmetric_blocks() -> None:
    with pytest.raises(ValueError, match="A must have shape"):
        ABDStiffness(
            A=np.zeros((2, 2)),
            B=np.zeros((3, 3)),
            D=np.zeros((3, 3)),
            As=np.zeros((2, 2)),
        )

    with pytest.raises(ValueError, match="B must be symmetric"):
        ABDStiffness(
            A=np.eye(3),
            B=np.array([[1.0, 2.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
            D=np.eye(3),
            As=np.eye(2),
        )


@pytest.mark.parametrize("scale", [1.0e-12, 1.0, 1.0e12])
def test_abd_block_constructor_projects_only_relative_roundoff_asymmetry(
    scale: float,
) -> None:
    B = scale * np.eye(3)
    B[0, 1] = 4.0 * np.finfo(np.float64).eps * scale

    stiffness = ABDStiffness(
        A=scale * np.eye(3),
        B=B,
        D=scale * np.eye(3),
        As=scale * np.eye(2),
    )

    np.testing.assert_array_equal(stiffness.C8, stiffness.C8.T)
    np.testing.assert_array_equal(stiffness.B, stiffness.B.T)

    B[0, 1] = 1.0e-6 * scale
    with pytest.raises(ValueError, match="B must be symmetric"):
        ABDStiffness(
            A=scale * np.eye(3),
            B=B,
            D=scale * np.eye(3),
            As=scale * np.eye(2),
        )


@pytest.mark.parametrize("scale", [1.0e-12, 1.0, 1.0e12])
def test_abd_from_tangent_projects_only_relative_roundoff_block_asymmetry(
    scale: float,
) -> None:
    tangent = np.zeros((8, 8))
    tangent[0:3, 0:3] = scale * np.diag([10.0, 8.0, 3.0])
    tangent[3:6, 3:6] = scale * np.diag([5.0, 4.0, 2.0])
    tangent[6:8, 6:8] = scale * np.diag([10.0, 8.0])
    B = scale * np.array(
        [
            [3.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [0.0, 0.0, 0.8],
        ]
    )
    B[0, 1] += 4.0 * np.finfo(np.float64).eps * scale
    tangent[0:3, 3:6] = B
    tangent[3:6, 0:3] = B.T

    stiffness = ABDStiffness.from_tangent(tangent)

    np.testing.assert_array_equal(stiffness.B, stiffness.B.T)

    tangent[0, 4] += 1.0e-6 * scale
    tangent[4, 0] = tangent[0, 4]
    with pytest.raises(ValueError, match="tangent B block"):
        ABDStiffness.from_tangent(tangent)


def test_abd_from_tangent_rejects_unsupported_transverse_shear_coupling() -> None:
    tangent = np.eye(8)
    tangent[0, 6] = 1.0e-3
    tangent[6, 0] = 1.0e-3

    with pytest.raises(ValueError, match="transverse-shear coupling"):
        ABDStiffness.from_tangent(tangent)


def test_abd_stiffness_rejects_bad_eta_shape() -> None:
    stiffness = _stiffness()

    with pytest.raises(ValueError, match="eta must have shape"):
        stiffness.energy(np.zeros(7))


def test_abd_stiffness_coefficients_expose_named_matrix_terms() -> None:
    A = np.array(
        [
            [10.0, 1.0, 2.0],
            [1.0, 12.0, 3.0],
            [2.0, 3.0, 4.0],
        ]
    )
    B = np.array(
        [
            [0.1, 0.2, 0.3],
            [0.2, 0.4, 0.5],
            [0.3, 0.5, 0.6],
        ]
    )
    D = np.array(
        [
            [5.0, 0.7, 0.8],
            [0.7, 6.0, 0.9],
            [0.8, 0.9, 2.0],
        ]
    )
    As = np.array([[7.0, 0.25], [0.25, 8.0]])
    stiffness = ABDStiffness(A=A, B=B, D=D, As=As)

    coefficients = stiffness.coefficients

    assert isinstance(coefficients, ABDStiffnessCoefficients)
    assert pytest.approx(A[0, 0]) == coefficients.A11
    assert pytest.approx(A[0, 2]) == coefficients.A16
    assert pytest.approx(A[1, 2]) == coefficients.A26
    assert pytest.approx(A[2, 2]) == coefficients.A66
    assert pytest.approx(B[0, 1]) == coefficients.B12
    assert pytest.approx(B[2, 2]) == coefficients.B66
    assert pytest.approx(D[0, 1]) == coefficients.D12
    assert pytest.approx(D[1, 2]) == coefficients.D26
    assert pytest.approx(D[2, 2]) == coefficients.D66
    assert coefficients.As11 == pytest.approx(As[0, 0])
    assert coefficients.As12 == pytest.approx(As[0, 1])
    assert coefficients.As22 == pytest.approx(As[1, 1])


def test_orthotropic_coefficients_use_modified_twisting_coefficient() -> None:
    stiffness = _stiffness()

    coefficients = stiffness.orthotropic_coefficients()

    assert isinstance(coefficients, OrthotropicStiffnessCoefficients)
    assert coefficients.Ebar_x == pytest.approx(stiffness.A[0, 0])
    assert coefficients.Ebar_y == pytest.approx(stiffness.A[1, 1])
    assert coefficients.Ebar_xy == pytest.approx(stiffness.A[0, 1])
    assert coefficients.Gbar_xy == pytest.approx(stiffness.A[2, 2])
    assert coefficients.Dbar_x == pytest.approx(stiffness.D[0, 0])
    assert coefficients.Dbar_y == pytest.approx(stiffness.D[1, 1])
    assert coefficients.Dbar_xy == pytest.approx(2.0 * stiffness.D[0, 1] + 4.0 * stiffness.D[2, 2])
    assert coefficients.Dbar_xy != pytest.approx(stiffness.D[2, 2])
    assert coefficients.Cbar_x == pytest.approx(stiffness.B[0, 0])
    assert coefficients.Kbar_xy == pytest.approx(stiffness.B[2, 2])
    assert coefficients.warnings == ()
    assert coefficients.unsupported_terms == {}


def test_orthotropic_coefficients_warn_about_off_axis_terms_without_failing() -> None:
    A = np.array(
        [
            [10.0, 1.0, 0.2],
            [1.0, 12.0, 0.3],
            [0.2, 0.3, 4.0],
        ]
    )
    D = np.array(
        [
            [5.0, 0.0, 0.4],
            [0.0, 6.0, 0.5],
            [0.4, 0.5, 2.0],
        ]
    )
    stiffness = ABDStiffness(A=A, B=np.zeros((3, 3)), D=D, As=np.eye(2))

    with pytest.warns(UserWarning, match="off-axis ABD terms"):
        coefficients = stiffness.orthotropic_coefficients(tolerance=1.0e-12)

    assert coefficients.Dbar_xy == pytest.approx(8.0)
    assert coefficients.warnings == ("orthotropic_reduction_off_axis_terms_present",)
    assert coefficients.unsupported_terms == {
        "A16": pytest.approx(0.2),
        "A26": pytest.approx(0.3),
        "D16": pytest.approx(0.4),
        "D26": pytest.approx(0.5),
    }


def test_orthotropic_reduction_ignores_unit_scaled_rotation_roundoff() -> None:
    material = OrthotropicPlyMaterial(
        E1=30.0e12,
        E2=3.0e12,
        G12=2.0e12,
        nu12=0.2,
        G13=1.7e12,
        G23=1.1e12,
    )
    original = laminate_plate([Ply(material=material, thickness=0.1)])
    quarter = original.rotate(np.pi / 2)
    assert quarter.orthotropic_coefficients(tolerance=0.0, relative_tolerance=0.0).warnings == ()
    # Perturb the exact quarter turn by one representable increment.
    # The resulting nonzero coupling must survive for the absolute-only check.
    stiffness = original.rotate(float(np.nextafter(np.pi / 2, 0.0)))

    coefficients = stiffness.orthotropic_coefficients()

    assert coefficients.warnings == ()
    assert coefficients.unsupported_terms == {}
    with pytest.warns(UserWarning, match="off-axis ABD terms"):
        stiffness.orthotropic_coefficients(
            tolerance=1.0e-9,
            relative_tolerance=0.0,
        )


def test_reduced_orthotropic_properties_recover_isotropic_plate_constants() -> None:
    material = IsotropicMaterial(E=70.0e9, nu=0.3)
    thickness = 0.012
    stiffness = isotropic_plate(material, thickness=thickness)

    reduced = stiffness.reduced_orthotropic_properties(t_eff=thickness)

    assert isinstance(reduced, ReducedOrthotropicProperties)
    assert reduced.t_eff == pytest.approx(thickness)
    assert pytest.approx(material.E) == reduced.E1
    assert pytest.approx(material.E) == reduced.E2
    assert pytest.approx(material.E / (2.0 * (1.0 + material.nu))) == reduced.G12
    assert reduced.nu12 == pytest.approx(material.nu)
    assert reduced.nu21 == pytest.approx(material.nu)
    assert reduced.warnings == ()
    assert reduced.metadata["source"] == "reduced_orthotropic_properties"


def test_reduced_orthotropic_properties_recover_known_orthotropic_compliance() -> None:
    t_eff = 0.25
    E1 = 120.0
    E2 = 60.0
    G12 = 25.0
    nu12 = 0.28
    nu21 = nu12 * E2 / E1
    compliance = np.array(
        [
            [1.0 / E1, -nu12 / E1, 0.0],
            [-nu21 / E2, 1.0 / E2, 0.0],
            [0.0, 0.0, 1.0 / G12],
        ]
    )
    A = np.linalg.inv(compliance) * t_eff
    stiffness = ABDStiffness(A=A, B=np.zeros((3, 3)), D=np.eye(3), As=np.eye(2))

    reduced = stiffness.reduced_orthotropic_properties(t_eff=t_eff)

    assert pytest.approx(E1) == reduced.E1
    assert pytest.approx(E2) == reduced.E2
    assert pytest.approx(G12) == reduced.G12
    assert reduced.nu12 == pytest.approx(nu12)
    assert reduced.nu21 == pytest.approx(nu21)


def test_homogenization_result_delegates_reduced_orthotropic_properties() -> None:
    stiffness = isotropic_plate(IsotropicMaterial(E=10.0, nu=0.25), thickness=0.2)
    validity = ValidityReport(
        h_over_R=None,
        p_over_R=None,
        p_over_L_response=None,
        coupling_ratios={},
        warnings=(),
    )
    result = HomogenizationResult(
        stiffness=stiffness,
        validity=validity,
        diagnostics={},
        assumptions=(),
        source="imported",
    )

    reduced = result.reduced_orthotropic_properties(t_eff=0.2)

    assert reduced == stiffness.with_validity(validity).reduced_orthotropic_properties(t_eff=0.2)


def test_homogenization_result_delegates_coefficient_views() -> None:
    stiffness = isotropic_plate(IsotropicMaterial(E=10.0, nu=0.25), thickness=0.2)
    validity = ValidityReport(
        h_over_R=None,
        p_over_R=None,
        p_over_L_response=None,
        coupling_ratios={},
        warnings=(),
    )
    result = HomogenizationResult(
        stiffness=stiffness,
        validity=validity,
        diagnostics={},
        assumptions=(),
        source="imported",
    )

    assert result.coefficients == result.stiffness.coefficients
    assert result.orthotropic_coefficients() == result.stiffness.orthotropic_coefficients()


def test_reduced_orthotropic_properties_reject_invalid_inputs() -> None:
    stiffness = _stiffness()

    with pytest.raises(ValueError, match="t_eff must be finite and positive"):
        stiffness.reduced_orthotropic_properties(t_eff=0.0)
    with pytest.raises(ValueError, match="tolerance must be finite and nonnegative"):
        stiffness.reduced_orthotropic_properties(t_eff=1.0, tolerance=-1.0)
    with pytest.raises(ValueError, match="relative_tolerance must be finite and nonnegative"):
        stiffness.reduced_orthotropic_properties(
            t_eff=1.0,
            relative_tolerance=-1.0,
        )
    with pytest.raises(ValueError, match="relative_tolerance must be finite and nonnegative"):
        stiffness.orthotropic_coefficients(relative_tolerance=-1.0)

    singular = ABDStiffness(
        A=np.diag([1.0, 0.0, 1.0]),
        B=np.zeros((3, 3)),
        D=np.eye(3),
        As=np.eye(2),
    )
    with pytest.raises(ValueError, match="A block must be invertible"):
        singular.reduced_orthotropic_properties(t_eff=1.0)


def test_reduced_orthotropic_properties_warn_about_discarded_terms() -> None:
    A = np.array(
        [
            [10.0, 1.0, 0.2],
            [1.0, 12.0, 0.3],
            [0.2, 0.3, 4.0],
        ]
    )
    B = np.diag([0.1, 0.0, 0.0])
    D = np.array(
        [
            [5.0, 0.0, 0.4],
            [0.0, 6.0, 0.5],
            [0.4, 0.5, 2.0],
        ]
    )
    validity = ValidityReport(
        h_over_R=None,
        p_over_R=None,
        p_over_L_response=None,
        coupling_ratios={"B_fro": 0.2},
        warnings=("membrane_bending_coupling_exceeds_threshold",),
    )
    stiffness = ABDStiffness(A=A, B=B, D=D, As=np.eye(2), validity=validity)

    reduced = stiffness.reduced_orthotropic_properties(t_eff=1.0, tolerance=1.0e-12)

    assert reduced.warnings == (
        "membrane_bending_coupling_discarded",
        "off_axis_membrane_coupling_discarded",
        "off_axis_bending_coupling_discarded",
        "validity_membrane_bending_coupling_exceeds_threshold",
    )
