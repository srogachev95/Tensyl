"""Coupled drawing derivatives compared with complete independent solves."""

import runpy
from math import pi
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
EXAMPLE = Path(__file__).resolve().parents[1] / "docs/examples/scripts/shape.py"


def test_change_radius_at_constant_volume_and_fixed_counts():
    example = runpy.run_path(str(EXAMPLE))
    v = example["radius"]
    r = v.value
    # Count material by unrolling the barrel and counting each crossing
    # once. Overlap volume is constant at fixed rib counts and widths.
    dlength = -2 * example["volume"] / (pi * r**3) - 4 / 3
    expected = 2700 * (
        8 * pi * r * 0.003
        + 2 * pi * (4 + r * dlength) * 0.002
        + 0.025 * (0.002 * 150 * dlength + 0.002 * 30 * 2 * pi)
    )
    assert v.mass_gradient == pytest.approx(expected, rel=1e-7)
    assert v.volume_gradient == pytest.approx(0.0, abs=2e-9)

    def solve(x):
        model = example["draw"](x)
        s = model.solve(example["proof"])
        limit = model.buckling(example["vacuum"], orders=range(81), rtol=1e-6, tolerance=1e-9)
        assert limit.order == example["critical"].order
        (mode,) = limit.modes
        # Interpolate between signs using only the two witnesses.
        factor = limit.lower + (limit.upper - limit.lower) * mode.lower_work / (
            mode.lower_work - mode.upper_work
        )
        return np.array([example["tip"](s), factor])

    h = 2.0e-4
    expected = (solve(r + h) - solve(r - h)) / (2 * h)
    # Both the slightly perturbed mode shape and the brackets affect this comparison.
    assert example["response"].gradient("tip")["radius"] == pytest.approx(expected[0], rel=1e-6)
    assert example["critical"].gradient["radius"] == pytest.approx(expected[1], rel=1e-5)


def tube(r, *, elements=8):
    metal = ts.IsotropicMaterial(E=70e9, nu=0.3, density=2700, alpha=23e-6)
    shell = ts.Shell(
        surface=ts.Cylinder(r, 2),
        section=ts.prepare(ts.Skin(thickness=0.005, material=metal)),
        elements=elements,
    )
    land = ts.Land(
        section=ts.prepare(ts.Skin(thickness=0.009, material=metal)), width=0.1, count=3, angle=0.2
    )
    return (
        ts.Assembly({"tube": shell})
        .prepare(start=ts.Edge.clamped(), end=ts.Edge())
        .with_regions({"tube": (land,)})
        .fourier(orders=range(4))
    )


@pytest.mark.parametrize("geometry", ["linear", "nonlinear"])
def test_lever_arm_thermal_load_and_fixed_width_lands(geometry):
    radius = ts.DesignVariable(name="radius", value=0.8, step=5e-6, build=tube)
    case = ts.Case(name="service", delta_temperature=-12, axial_force=-20000)
    loads = (ts.BendingMoment(moment=30000, angle=0.7),)
    probes = {
        "land": ts.Probe("tube", "N11", u=0.7, theta=0.2),
        "bay": ts.Probe("tube", "sigma22", u=0.2, theta=0.8, fiber="outward"),
        "w": ts.Probe("tube", "radial", u=1, theta=0.3),
    }

    def run(r):
        return tube(r).solve(case, loads=loads, geometry=geometry, tolerance=1e-10)

    solution = run(radius.value)
    jac = solution.linearize(probes, wrt=(radius, "load.0.scale"), method="adjoint")
    assert jac.variables == ("radius", "load.0.scale")
    assert radius.mass_gradient == pytest.approx(2 * pi * 2 * 0.005 * 2700, rel=1e-9)

    def read(x):
        s = run(x)
        return np.array([p(s) for p in probes.values()])

    h = 2e-5
    expected = (read(0.8 + h) - read(0.8 - h)) / (2 * h)
    np.testing.assert_allclose(jac.jacobian[:, 0], expected, rtol=2e-6)
    edge = ts.Probe("tube", "N11", u=0.7, theta=0.2 + 0.05 / 0.8)
    with pytest.raises(ValueError, match="land edge"):
        solution.linearize({"edge": edge}, wrt=radius)


def test_reject_different_discretizations_and_nominal_drawings():
    with pytest.raises(ValueError, match="topology"):
        ts.DesignVariable(
            name="radius",
            value=0.8,
            step=1e-4,
            build=lambda r: tube(r, elements=8 if r <= 0.8 else 9),
        )
    v = ts.DesignVariable(name="radius", value=0.8, step=1e-4, build=tube)
    solution = tube(0.81).solve(ts.Case(name="idle"), geometry="linear")
    probes = {"x": ts.Probe("tube", "axial", u=0.4)}
    with pytest.raises(ValueError, match="nominal"):
        solution.linearize(probes, wrt=v)
    with pytest.raises(ValueError, match="already exists"):
        solution.linearize(
            probes, wrt=ts.DesignVariable(name="axial_force", value=0.81, step=1e-4, build=tube)
        )
