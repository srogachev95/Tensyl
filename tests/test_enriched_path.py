"""A signed minimum load and a detected first event are different outputs."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
from tests.test_accuracy import models
from tests.test_stage_capability import fixture


def test_minimum_pressure_at_preload_and_first_event():
    m, test = fixture()
    opts = ts.Accuracy(max_order=6)
    preload = ts.Case(name="bias", increments={"cap": -20000})
    early = m.capability(test, preload=preload, accuracy=opts, required=-50000)
    full = m.capability(test, preload=preload, accuracy=opts)
    assert early.requirement == "pass"
    assert early.bound == -50000
    assert early.convergence.history[-1]["drift"] is None
    assert early.convergence.quantity("bound")["change"] is None
    assert early.convergence.quantity("bound")["status"] == "resolved"
    assert early.convergence.quantity("critical")["status"] == "unchecked"
    assert full.convergence.quantity("critical")["estimate"] == full.critical
    assert early.critical is early.bracket is None and early.modes == ()
    assert len(early.history) < len(full.history)
    assert full.critical == pytest.approx(-258619 + 20000, rel=2e-4)
    assert full.requirement is None
    failed = m.capability(test, accuracy=opts, required=-300000)
    assert failed.requirement == "fail"
    assert failed.critical == pytest.approx(-258619, rel=2e-4)
    assert m.capability(test, orders=range(4), required=-5e4).requirement == "unresolved"
    for bad in (0, 1, -500000, np.nan):
        with pytest.raises(ValueError, match="requirement"):
            m.capability(test, accuracy=opts, required=bad)


def test_bounded_compression_and_unresolved_threshold():
    from tensyl.shells.analysis.capability import verdict

    assert verdict(-10, None, (-9.9999, -10.0001), []) == "unresolved"
    assert verdict(-10, None, (-9.0, -9.1), [dict(bracket=(-11.0, -11.1))]) == "unresolved"
    m, _ = models(contrast=1.2)
    load = ts.Case(name="compression", axial_force=-1e6, caps=True)
    opts = ts.Accuracy(max_order=12, max_pairs=4, motion=0.1, work=0.01)
    result = m.buckling(load, required_factor=0.25, accuracy=opts, tolerance=1e-8, intervals=2)
    assert result.requirement == "pass", result.convergence.history[-1]
    assert result.bound == 0.25 and result.factor is None
    assert result.convergence.table().height == 2
    assert all(s.balance is not None for s in result.samples)
    for level in result.convergence.history:
        assert len(level["equilibria"]) == level["sample_count"]
        assert level["equilibria"][0]["factor"] == 0.0
        assert level["equilibria"][-1]["factor"] == 0.25
        assert level["equilibria"][0]["basis"]["knots"]
        assert all(len(s["ratios"]) == 2 for s in level["families"])


def test_enriched_stage_path_with_unpressurized_shell():
    _, m = models(contrast=1.25)
    run = m.capability(
        ts.Action("b.end", axial=-1e6),
        steps=1,
        required=-1e5,
        accuracy=ts.Accuracy(max_order=6, motion=0.2, work=0.01),
    )
    # A coupled stage records positivity only. Reaching the target twice
    # does not establish separation from a missed loss of stability.
    assert run.requirement == "unresolved"
    assert run.bound == -1e5
    assert run.convergence.quantity("bound")["quality"] == "estimate"
    assert run.convergence.quantity("bound")["reason"] == "tested_limit"
    assert run.convergence.history[-1]["drift"] is None
    for row in run.convergence.history:
        assert len(row["equilibria"]) == row["sample_count"]
        assert row["bound"] == -1e5
        assert len(row["equilibria"][0]["basis"]["knots"]) == 6


def test_linear_stage_checks_left_and_right_modes_in_a_larger_basis():
    _, model = models(contrast=1.2)
    run = model.capability(
        ts.Action("b.end", axial=-1e9),
        accuracy=ts.Accuracy(max_order=6, motion=0.1, work=0.01),
        method="linear",
    )
    report = run.convergence
    row = report.history[-1]
    assert report.table().height == 2
    assert row["growth"] and max(row["mode_tests"]) > 6
    # The unloaded axial pencil is symmetric. Both witnesses should
    # give the same wider-space error even if they differ in sign.
    left, right = row["mode_errors"]
    assert left > 0 and left == pytest.approx(right, rel=1e-7)
    assert run.prediction < 0 and run.critical is None


def test_enriched_pressure_on_common_dome_with_fixed_inventory():
    from dataclasses import replace

    from tests.test_stage_fluids import tank

    a = tank()
    shell = a.parts["first"]
    stock = ts.prepare(ts.Skin(thickness=0.013, material=shell.section.wall.material))
    band = ts.Pattern(span=0.15, angle=0.42).region("land", stock)
    model = replace(a, parts={**a.parts, "first": replace(shell, regions=(band,))}).prepare(
        supports={"base": ts.Edge.clamped()}
    )
    m = model.fourier((0, 1, 2), enrichment="fixed")
    fuel = ts.Fill(fraction=0.5, density=900, ullage_pressure=150000)
    case = ts.Case(name="wet", acceleration=9.81, cavities={"a": fuel, "b": 150000})
    s = m.solve(case)
    assert s.liquids["a"].volume == pytest.approx(np.pi, rel=2e-9)
    assert 2 * np.pi * s.connection("base").reaction[0, 0] == pytest.approx(
        900 * np.pi * 9.81, rel=1e-7
    )
    p = s.pressure("dome", u=0.4, theta=0.4)
    assert p["total"] == pytest.approx(p["faces"]["b"] - p["faces"]["a"], abs=1e-7)


def test_pads_and_concentrated_arc_with_offset():
    from tests.test_pads import sleeve

    model, action = sleeve(0.23)
    m = model.fourier(range(3), loads=[action], enrichment="fixed")
    s = m.solve(loads=[action], geometry="linear")
    pads = s.connection("joint").pads()
    assert pads.height == 4 and len(m.space.knots) == 10
    assert abs(pads["axial"].sum()) == pytest.approx(1000, rel=2e-7)
    np.testing.assert_allclose(s.connection("joint").balance(), 0, atol=2e-5)


def test_sector_reports_individual_pad_actions_on_the_full_ring():
    from tests.test_pads import sleeve

    stage, _ = sleeve(0.23)
    model = stage.fourier((0, 4), enrichment="fixed")
    assert model.repeats == 4 and len(model.space.knots) == 2
    result = model.solve(loads=[ts.Action("b.end", axial=1000)], geometry="linear")
    pads = result.connection("joint").pads()
    assert pads.height == 4
    np.testing.assert_allclose(abs(pads["axial"].to_numpy()), 250.0, rtol=2.0e-7)
    np.testing.assert_allclose([pads[k].sum() for k in ("fy", "fz", "my", "mz")], 0.0, atol=1.0e-8)


def test_wider_mode_equation_is_a_separate_check():
    m, _ = models(contrast=1.25)
    a = m.fourier(orders=(0, 3), enrichment="fixed").solve(
        ts.Case(name="press", pressure=100, caps=True, axial_force=-1.0e6), geometry="linear"
    )
    b = a.linear_buckling(accuracy=ts.Accuracy(max_order=9))
    h = b.convergence.history[-1]
    assert max(h["mode_tests"]) >= 12 and h["growth"]
    assert h["mode_residual"] >= 0


@pytest.mark.slow
def test_suction_first_loss_on_a_bonded_two_strip_shell():
    # The twofold equilibrium can lose stability in the odd family.
    material = ts.IsotropicMaterial(70e9, 0.33)

    def plate(t):
        return ts.prepare(ts.Skin(thickness=t, material=material))

    shell = ts.Shell(
        surface=ts.Cylinder(2, 16),
        section=plate(0.01),
        elements=8,
        regions=(ts.Land(section=plate(0.008), count=2, width=0.24),),
    )
    base = ts.Assembly({"body": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    vacuum = ts.Case(name="suction", pressure=-12000, caps=True)
    m = base.fourier(orders=range(0, 7, 2), enrichment="fixed")
    options: dict = dict(orders=range(7), intervals=2, rtol=0.002, tolerance=1.0e-8)
    scan = m.buckling(vacuum, cyclic=True, **options)
    full = m.buckling(vacuum, **options)
    # Compare the automatic path on two equilibrium and perturbation spaces.
    # Use loose motion and work limits to isolate the equilibrium force check.
    control = ts.Accuracy(max_order=10, motion=0.1, work=0.01)
    path = base.trace(vacuum, step=0.25, steps=8, tolerance=1.0e-8, accuracy=control)
    traced = path.buckling(accuracy=control, cyclic=True, rtol=0.002)
    assert traced.convergence is not None
    assert all(r["outcome"] == "bracketed" for r in traced.convergence.history)
    assert traced.convergence.quantity("factor")["status"] == "resolved"
    assert [r["mode_order"] for r in traced.convergence.history] == [3, 3]
    assert len(traced.convergence.history[-1]["mode_orders"]) > 1
    assert traced.convergence.history[-1]["mode_residual"] < np.sqrt(control.work)
    assert scan.status == full.status == traced.status == "bracketed"
    assert (scan.lower, scan.upper) == (full.lower, full.upper)
    assert scan.lower_work is not None and scan.upper_check is not None
    assert scan.lower_work > 0 > scan.upper_check.ratio
    assert traced.factor == pytest.approx(scan.factor, rel=0.002)
    assert scan.upper_check.dominant_order == traced.order == 3
    # Compare with a distinct angular approximation, same meridian mesh.
    ordinary = base.fourier(orders=range(0, 49, 2)).buckling(
        vacuum, orders=range(49), intervals=2, cyclic=True, rtol=0.002, tolerance=1.0e-8
    )
    assert ordinary.factor == pytest.approx(scan.factor, rel=0.006)


@pytest.mark.slow
def test_patterned_cap_refines_a_failed_load_step_before_a_turn():
    """A failed pressure increment must not masquerade as the first instability."""
    from dataclasses import replace

    base, test = fixture(elements=5)
    cap = base.assembly.parts["cap"]
    insert = ts.Land(
        section=ts.prepare(ts.Skin(thickness=0.00205, material=cap.section.wall.material)),
        count=1,
        span=0.25,
        start=0.3,
        end=0.85,
    )
    stage = ts.Assembly({"cap": replace(cap, regions=(insert,))}, rings={}).prepare(
        supports={"cap.end": ts.Edge.clamped()}
    )
    run = stage.capability(test, steps=2, accuracy=ts.Accuracy(max_order=5))
    low, high = run.convergence.history
    assert low["outcome"] == high["outcome"] == "turning_point"
    assert low["rejected"] and high["rejected"]
    # Check the signs of virtual work on each side, independent of the pressure estimate.
    assert len(run.modes) == 1
    before, after = run.modes[0].work
    assert before > 0 > after
    assert high["drift"] < 0.005
    assert high["mode_errors"][0] == pytest.approx(high["mode_errors"][1], rel=1e-6)
    # The mode still reaches the upper search boundary.
    assert "coupled_basis_edge" in run.findings
    assert run.critical is None and run.status == "unresolved"
    assert run.convergence.quantity("critical")["estimate"] == run.event.load


def test_signed_endpoint_change_can_keep_a_non_straddling_decision_pending():
    from tensyl.shells.analysis.capability import verdict

    for sign in (1, -1):

        def check(coarse, fine, direction=sign):
            history = [
                dict(quality="settled", bracket=[direction * x for x in pair])
                for pair in (coarse, fine)
            ]
            return verdict(direction * 10, None, history[-1]["bracket"], history)

        assert check((9.88, 9.89), (9.90, 9.91)) == "unresolved"
        assert check((9.0, 9.01), (9.01, 9.02)) == "fail"
        assert check((11.0, 11.01), (11.01, 11.02)) == "pass"
        assert check((9.8, 10.2), (10.1, 10.2)) == "unresolved"


@pytest.mark.parametrize("sign", [1, -1])
def test_signed_limit_uses_both_bracket_endpoints(sign):
    from tensyl.shells.analysis.capability import verdict

    def decision(prior, current):
        rows = [
            dict(bracket=[sign * x for x in pair], quality="settled") for pair in (prior, current)
        ]
        return verdict(sign * 100, None, rows[-1]["bracket"], rows)

    assert decision((90, 92), (91, 92)) == "fail"
    assert decision((110, 111), (109, 111)) == "pass"
    assert decision((96, 99), (98, 99)) == "unresolved"
    assert decision((101, 104), (101, 102)) == "unresolved"
    assert decision((99, 101), (99, 101)) == "unresolved"
