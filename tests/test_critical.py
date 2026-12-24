"""Independent critical-factor differences, mode isolation and modal work."""

import runpy
from dataclasses import replace
from pathlib import Path

import pytest

import tensyl as ts

pytest.importorskip("jax")
EXAMPLE = Path(__file__).resolve().parents[1] / "docs/examples/scripts/critical.py"


def secant(scan):
    # Resolve the very small factor shift due to a preload change with
    # both ends of the bracketing analysis. No sensitivity terms enter.
    (mode,) = scan.modes
    return scan.lower + (scan.upper - scan.lower) * mode.lower_work / (
        mode.lower_work - mode.upper_work
    )


def test_preload_and_compression_multipliers_against_perturbed_searches():
    study = runpy.run_path(str(EXAMPLE))
    model = study["model"]
    preload, step = study["pressure"], study["compression"]

    def solve(m=model, p=preload):
        return m.buckling(step, preload=p, orders=range(35), intervals=4, rtol=1.0e-7)

    scan = solve()
    keys = ("tube.thickness", "preload.pressure", "increment.axial_force", "preload.axial_force")
    result = scan.linearize(wrt=keys)
    assert scan.order == result.order == 11
    assert result.bracket[0] < result.factor < result.bracket[1]
    assert result.separation > 10 and result.slope_error < 0.001 and result.residual < 1e-8
    assert result.table()["variable"].to_list() == list(keys)
    # Changing the force unit rescales the factor inversely. Moving a
    # constant part of this same load to preload just translates the origin.
    assert result.gradient[keys[2]] == pytest.approx(-result.factor / step.axial_force, rel=1e-12)
    assert result.gradient[keys[3]] == pytest.approx(-1.0 / step.axial_force, rel=1e-12)
    for k, h in ((keys[0], 1.5e-6), (keys[1], 100.0)):
        perturbed = []
        for sign in (-1, 1):
            if k == keys[0]:
                s = solve(m=model.resize({k: study["gauge"] + sign * h}))
            else:
                s = solve(p=replace(preload, pressure=preload.pressure + sign * h))
            assert s.order == scan.order
            perturbed.append(secant(s))
        # The finite bracket and finite step both affect the slope.
        assert result.gradient[k] == pytest.approx(
            (perturbed[1] - perturbed[0]) / (2 * h), rel=1.0e-4
        )

    with pytest.raises(ValueError, match="variables"):
        scan.linearize(wrt="pressure")
    with pytest.raises(ValueError, match="isolated"):
        model.buckling(replace(step, axial_force=-100.0), orders=(0, 11), intervals=2).linearize()
    coarse = model.buckling(step, preload=preload, orders=range(35), intervals=2, rtol=0.05)
    assert len(coarse.modes) > 1
    with pytest.raises(ValueError, match="isolated"):
        coarse.linearize()


def test_actual_smeared_orthogrid_under_vacuum_and_thermal_preload():
    setup = runpy.run_path(str(EXAMPLE))
    grid = ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.017,
        stringers=ts.Ribs(width=0.0016, pitch=0.075),
        rings=ts.Ribs(width=0.0012, pitch=0.12),
        side="inward",
        material=ts.IsotropicMaterial(70e9, 0.3, density=2700.0, alpha=23e-6),
    )
    m = setup["model"]
    parts = {"b": ts.Shell(surface=ts.Cylinder(1.5, 3.0), section=ts.prepare(grid), elements=48)}
    model = ts.Assembly(parts).prepare(start=m.start, end=m.end)
    step = ts.Case(name="vacuum", pressure=-1e5, caps=True)

    def run(m, dt):
        return m.buckling(
            step,
            preload=ts.Case(name="thermal", delta_temperature=dt),
            orders=range(41),
            intervals=3,
            rtol=1.0e-6,
        )

    baseline = run(model, -5.0)
    keys = (*model.dimensions, "preload.delta_temperature", "increment.pressure")
    result = baseline.linearize(wrt=keys)
    assert result.gradient["increment.pressure"] == pytest.approx(-result.factor / step.pressure)
    for k in keys[:-1]:
        x = result.inputs[k]
        h = abs(x) * 1e-3
        perturbed = []
        for sign in (-1, 1):
            s = (
                run(model.resize({k: x + sign * h}), -5.0)
                if k in model.dimensions
                else run(model, x + sign * h)
            )
            assert s.order == result.order
            perturbed.append(secant(s))
        assert result.gradient[k] == pytest.approx(
            (perturbed[1] - perturbed[0]) / (2 * h), rel=2.0e-4
        )
