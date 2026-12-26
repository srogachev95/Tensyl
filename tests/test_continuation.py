"""Continuation through pressure folds, fixed load consistency and a singular tangent."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tensyl.shells.analysis.continuation import _border


def test_augmented_equations_cross_an_exactly_singular_structural_block():
    K = np.array([[1.0, 1.0, 0.0], [0.3, 0.0, 0.0]])
    column = np.array([1.0, -0.6, 2.0])
    row = np.array([0.0, 0.2, 1.0, 0.0])
    load = np.array([0.5, 0.3, 0.1])
    x, pd = _border(K, column, row, load, 0.12)
    assert not pd
    matrix = np.array([[1, 0.3, 0, 1], [0.3, 1, 0, -0.6], [0, 0, 0, 2], [0, 0.2, 1, 0]])
    np.testing.assert_allclose(matrix @ x, np.r_[load, 0.12], atol=1.0e-13)


def test_cap_has_two_folds_and_a_lower_asymmetric_instability():
    data = runpy.run_path(str(Path(__file__).parents[1] / "docs/examples/scripts/cap.py"))
    path = data["path"]
    assert path.status == "turn_limit"
    peak, trough = path.turns
    assert peak.factor > trough.factor
    assert max(abs(t.load_rate) for t in path.turns) < 1e-8
    assert min(data["table"]["load_rate"]) < 0
    assert data["table"]["index"].to_list() == list(range(len(path.points)))
    check = data["check"]
    assert check.order == 2 and check.upper < trough.factor
    loss = path.buckling(orders=range(31), rtol=1.0e-5)
    assert loss.order == 2 and loss.turn is None and loss.status == "bracketed"
    assert loss.factor == pytest.approx(check.factor, rel=1.0e-5)
    assert loss.work[0][0] > 0.0 > loss.work[0][1]
    axis = path.buckling(orders=[0])
    assert axis.order == 0 and axis.turn is not None
    assert axis.factor == pytest.approx(peak.factor, rel=1.0e-8)
    assert data["table"]["pole"][0] == 0
    # A separate mesh and a smaller step resolve each extremum to within
    # 1e-5 in load. The incident tangent must lose its axial order-zero
    # definiteness across the first fold.
    model = data["model"]
    fine = model.refine().trace(
        data["load"], step=0.025, steps=160, stop_after_turns=2, displacement_scale=0.001
    )
    assert fine.status == "turn_limit"
    for a, b in zip(path.turns, fine.turns, strict=True):
        assert a.factor == pytest.approx(b.factor, rel=1.0e-5)
        assert a.solution().at("cap", u=0.0).axial == pytest.approx(
            b.solution().at("cap", u=0.0).axial, rel=1.0e-5
        )
    i = next(i for i, p in enumerate(path.points) if p.load_rate < 0)
    assert path.points[i - 1].positive_definite and not path.points[i].positive_definite
    assert 2 in path.points[i - 1].solution().stability(orders=range(6)).nonpositive
    incomplete = model.trace(
        data["load"], step=5.0, steps=5, min_step=5.0, displacement_scale=0.001
    )
    assert incomplete.status == "step_too_small" and incomplete.rejected and not incomplete.turns
    assert incomplete.buckling(orders=range(4)).status == "incomplete_path"


def test_uniform_axial_response_and_prescribed_motion():
    t = 0.004
    metal = ts.IsotropicMaterial(70e9, 0.0, alpha=23e-6)
    tube = ts.Shell(
        surface=ts.Cylinder(2.0, 5.0),
        section=ts.prepare(ts.Skin(material=metal, thickness=t)),
        elements=8,
    )
    assembly = ts.Assembly({"tube": tube})
    base = assembly.prepare(start=ts.Edge.clamped(), end=ts.Edge())
    load = ts.Case(name="tension", axial_force=1e7)
    path = base.trace(load, steps=8, step=0.2)
    assert path.status == "step_limit" and not path.turns
    for p in path.points:
        r = p.solution()
        extension = r.at("tube", u=1.0).axial / 5
        # Green strain and the first Piola axial reaction.
        expected = 4 * np.pi * t * metal.E * (1 + extension) * (extension + 0.5 * extension**2)
        assert expected == pytest.approx(p.factor * load.axial_force, rel=1e-8, abs=1e-8)
        # Case.axial_force supplies a balanced pair, including the
        # start cut. No additional axial support force is needed.
        assert abs(r.reactions[0, 0]) <= 1e-8 * load.axial_force
    held = assembly.prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())
    motion = held.trace(ts.Case(name="pull", extension=0.025), steps=4, step=0.2)
    for p in motion.points:
        r = p.solution()
        assert r.at("tube", u=0.25).axial == pytest.approx(0.25 * 0.025 * p.factor, rel=1e-8)
        eps = 0.025 * p.factor / 5.0
        expected = 4 * np.pi * t * metal.E * (1 + eps) * (eps + 0.5 * eps**2)
        assert r.reactions[1, 0] == pytest.approx(expected, rel=1.0e-8)
    with pytest.raises(ValueError, match="nonzero"):
        base.trace(ts.Case(name="idle"))
    with pytest.raises(ValueError, match="min_step"):
        base.trace(load, step=0.1, min_step=0.2)
    with pytest.raises(ValueError, match="stop_after_turns"):
        base.trace(load, stop_after_turns=0)
    with pytest.raises(ValueError, match="names"):
        path.table({"step": ts.Probe("tube", "axial", u=0.0)})


def test_coupled_thermal_pressure_dead_loads_and_multiple_sections():
    metal = ts.IsotropicMaterial(70e9, 0.3, alpha=23.0e-6)
    sheet = ts.prepare(ts.Skin(material=metal, thickness=0.005))
    strip = ts.prepare(
        ts.Skin(material=replace(metal, alpha=19.0e-6), thickness=0.009, offset=-0.002)
    )
    shell = ts.Shell(surface=ts.Cylinder(1.5, 3.0), elements=6, section=sheet)
    base = ts.Assembly({"a": shell, "b": replace(shell, section=strip)}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge()
    )
    m = base.with_regions({"a": (ts.Land(section=strip, count=3, width=0.05),)}).fourier(
        orders=range(4)
    )
    preload = ts.Case(name="sealed", caps=True, pressure=40000, axial_force=3.0e5)
    loads = [ts.LateralForce(force=20000.0, angle=0.3)]
    prop = ts.Case(name="outside", pressure=-1000, axial_force=-2.5e5, delta_temperature=10.0)
    path = m.trace(
        prop, preload=preload, preload_loads=[ts.Torque(torque=3000.0)], loads=loads, steps=4
    )
    assert path.status == "step_limit"
    for p in path.points[::2]:
        r = p.solution()
        direct = m.solve(
            ts.Case(
                name="direct",
                caps=True,
                pressure=40000.0 - 1000.0 * p.factor,
                axial_force=3.0e5 - 2.5e5 * p.factor,
                delta_temperature=10.0 * p.factor,
            ),
            loads=[ts.Torque(torque=3000.0), ts.LateralForce(force=20000.0 * p.factor, angle=0.3)],
        )
        for k in m.orders:
            np.testing.assert_allclose(
                r.amplitude(k), direct.amplitude(k), rtol=1.0e-6, atol=1.0e-10
            )
        np.testing.assert_allclose(r.reactions, direct.reactions, rtol=1.0e-6, atol=0.02)
    # Check the analytic load column at fixed free motion separately
    # from the converged fixed-factor replays.
    p = path.points[-1]
    b = p._branch
    _, q, _, K = b._system(p._x)
    rhs = b._column(q, K)
    delta = np.zeros_like(p._x)
    delta[-1] = 0.001
    fd = (b._system(p._x + delta)[2] - b._system(p._x - delta)[2]) / 0.002
    fd[b.band.fixed] = 0.0
    assert np.linalg.norm(fd - rhs) < 1e-8 * np.linalg.norm(rhs)


def test_coupled_search_uses_every_trial_order_and_both_sides_of_fold():
    shell = ts.Shell(
        surface=ts.SphericalCap(1.0, half_angle_rad=0.13),
        elements=16,
        section=ts.prepare(ts.Skin(material=ts.IsotropicMaterial(70e9, 0.3), thickness=0.002)),
    )
    base = ts.Assembly({"cap": shell}).prepare(end=ts.Edge.clamped())
    load = ts.Case(name="external", pressure=-336000, caps=True)
    path = base.fourier(orders=[0, 3]).trace(
        load, steps=40, step=0.2, displacement_scale=0.001, stop_after_turns=1
    )
    assert path.status == "turn_limit"
    fold = path.turns[0]
    check = fold.solution().stability(orders=range(7))
    # There must be a near-null direction at the maximum and no earlier
    # instability in this order range. Guard against converging to the
    # second mode because the first is close to zero.
    assert abs(check.ratio) < 1e-7 and check.dominant_order == 0
    result = path.buckling(orders=range(7), rtol=1e-3)
    assert result.status == "bracketed" and result.order == 0
    assert result.turn is not None and result.after is not None
    assert result.factor == pytest.approx(fold.factor, rel=1e-8)
    assert result.work[0][0] > 0.0 > result.work[0][1]
    assert result.before.load_rate > 0.0 > result.after.load_rate
    limited = replace(path, points=path.points[:3], turns=(), status="step_limit")
    assert limited.buckling(orders=range(7)).status == "no_loss_sampled"
    with pytest.raises(ValueError, match="order zero"):
        path.buckling(orders=[3, 4])
