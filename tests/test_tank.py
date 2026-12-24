"""A single drawing through strength and elastic stability, including a fine mesh."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("jax")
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
    np.testing.assert_allclose(state.load_split().total[:3], state.membrane_force, rtol=1e-11)
    assert check.order == 5 and check.lower < 0.55385 < check.upper
    assert check.max_residual <= check.tolerance
    parts = check.modes[0].resolution()
    assert parts[1].participation > 0.99
    assert "hoop_pitch_over_half_wave" in parts[1].findings
    # Five waves at 1.5 m radius give a half-wave of 0.3 pi metres.
    assert parts[1].p_over_response[1] == pytest.approx(0.1 / (0.3 * np.pi), rel=1.0e-10)


def test_small_mode_work_on_graded_mesh_has_an_element_witness(tank):
    from tensyl.shells._fourier import FourierTangent
    from tensyl.shells.stability import _mode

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
