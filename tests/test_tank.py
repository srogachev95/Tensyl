"""A single drawing through strength and elastic stability, including a fine mesh."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("polars")
ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "docs/examples/scripts/tank.py"


@pytest.fixture(scope="module")
def tank():
    return runpy.run_path(str(SCRIPT))


def test_center_limit_load_split_and_resolution(tank):
    state = tank["center"]
    check = tank["limit"]
    # Thin closed-cylinder membrane balance, allowing updated geometry
    # and the eccentric grid to perturb the undeformed estimate.
    np.testing.assert_allclose(state.membrane_force[:2], [60000.0, 120000.0], rtol=0.002)
    np.testing.assert_allclose(state.load_split().sum(-2)[:3], state.membrane_force, rtol=1e-11)
    assert check.order == 5 and check.lower < 0.55385 < check.upper
    assert check.max_residual <= check.tolerance
    parts = check.modes[0].resolution()
    assert parts[1].participation > 0.99
    assert "hoop_pitch_over_half_wave" in parts[1].findings
    # Five waves at 1.5 m radius give a half-wave of 0.3 pi metres.
    assert parts[1].p_over_response[1] == pytest.approx(0.1 / (0.3 * np.pi), rel=1.0e-10)


def test_small_mode_work_on_graded_mesh_has_an_element_witness(tank):
    from tensyl.shells.analysis.stability import _mode
    from tensyl.shells.system.fourier import FourierTangent

    model = tank["tank"].refine(4)
    scan = tank["limit"]

    def tangent_at(factor):
        case = replace(tank["vacuum"], pressure=-80000.0 * factor)
        return FourierTangent(model.solve(case, tolerance=1.0e-8))

    lo = tangent_at(scan.lower)
    hi = tangent_at(scan.upper)
    mode = _mode(lo, hi, 5)
    # The global bound swamps the signed work for this highly graded
    # 640-element fixture. Evaluate at the physical quadrature points.
    assert mode.element_work is not None
    before, after = mode.element_work
    assert before > 0 > after
    np.testing.assert_allclose(
        [mode.lower_work, mode.upper_work], [before, after], rtol=0.05, atol=0.0
    )
    with pytest.raises(ArithmeticError):
        _mode(hi, hi, 5)


@pytest.mark.parametrize("limit", [1.4000001073352992, 1.4000001126807546])
def test_near_zero_endpoint_is_checked_on_both_sides_of_the_root(tank, limit):
    # A continuous sizing case at 288 elements. These two end loads
    # place a bisection point within 5e-9 of the order-five crossing,
    # once on either side. A naive witness failed the work agreement
    # check at one of the two endpoints on Apple arm64.
    model = (
        tank["tank"]
        .remesh(elements={"aft": 72, "barrel": 144, "forward": 72})
        .resize(
            {
                "aft.skin_thickness": 0.002,
                "forward.skin_thickness": 0.002,
                "barrel.skin_thickness": 0.001968588019564844,
                "barrel.web_height": 0.026558599669284 - 0.001968588019564844,
                "barrel.stringer_pitch": 2 * np.pi * 1.5 / 84,
                "barrel.ring_pitch": 4 / 30,
            }
        )
    )
    case = replace(tank["vacuum"], pressure=-42000)
    result = model.buckling(
        case, orders=range(11), max_factor=limit, intervals=8, rtol=2.0e-6, tolerance=1.0e-8
    )
    assert result.status == "bracketed" and result.order == 5
    assert result.upper - result.lower <= result.upper * 2.0e-6
    assert 0 < result.lower < result.upper <= limit
    assert result.factor == pytest.approx(1.1, abs=2.0e-6)
    assert len(result.samples) == len(result.solve_residuals)
    mode = result.modes[0]
    assert mode.lower_work > 0 > mode.upper_work
    # Whether cancellation occurs at a particular sample depends on
    # LAPACK and rounding. Verify the extra evidence whenever used.
    if result.unresolved_bracket:
        assert result.samples[-2:] == ((result.lower, ()), (result.upper, (5,)))
        assert all(a in dict(result.samples) for a in result.unresolved_bracket)
    if mode.element_work:
        assert mode.element_work[0] > 0 > mode.element_work[1]
