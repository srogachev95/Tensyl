"""Independent restricted-wave pressure anchors and end sensitivity of the updated shell."""

import runpy
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
bench = runpy.run_path(str(Path(__file__).parents[1] / "benchmarks/pressurized_cylinder.py"))


# Rerun of the independent sizing-library determinant, no empirical factors.
# Inputs and version are recorded in validation/pressurized-cylinder.md.
@pytest.mark.parametrize(
    "side,p,m,n,external",
    [
        ("inward", 0, 4, 8, 13092.727),
        ("inward", 20, 5, 8, 18461.507),
        ("inward", 50, 6, 7, 24657.892),
        ("outward", 20, 7, 7, 25460.356),
        ("outward", 40, 8, 4, 27973.679),
    ],
)
def test_restricted_wave_and_pressure_conventions(side, p, m, n, external):
    tube = bench["model"](side=side)
    section = tube.assembly.parts["barrel"].section
    result = bench["graham"](section, p)
    assert result[:2] == (m, n)
    assert result[2] == pytest.approx(external, abs=0.001)
    assert section.A[0, 0] == pytest.approx(3454690.05581375, rel=1.0e-12)
    assert abs(section.B[0, 0]) == pytest.approx(1557478.8954022985, rel=1.0e-12)


def test_inward_order_switch_and_outward_end_work():
    free = bench["model"]()
    constant = bench["unit"]
    assert -bench["compression"].axial_force == pytest.approx(2 * np.pi * 165 * constant)
    for pressure, order in ((0, 8), (20, 8), (50, 7)):
        updated = bench["limit"](free, pressure)
        _, _, reference = bench["graham"](free.assembly.parts["barrel"].section, pressure)
        assert updated.order == order
        assert updated.factor * constant == pytest.approx(reference, rel=0.015)
        assert updated.max_residual <= 1.0e-8
        # Independent cap contribution in the long central membrane.
        section = updated.lower_state.at("barrel", u=0.5)
        expected = pressure * 165 / 2 - updated.lower * constant
        assert float(section.membrane_force[0]) == pytest.approx(expected, rel=0.02)

    released, clamped = [
        bench["limit"](bench["model"](side="outward", rotation=fixed), 20)
        for fixed in (False, True)
    ]
    # The mode at a released end is conspicuously different although
    # the circumferential order is identical. Test the shape as well.
    assert released.order == clamped.order == 7
    assert released.factor < 0.88 * clamped.factor
    assert bench["end_fraction"](released) > 0.55
    assert bench["end_fraction"](clamped) < 0.16
    assert released.factor * constant == pytest.approx(20941, rel=0.002)
