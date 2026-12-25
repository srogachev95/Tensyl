"""Independent checks for signed readings and moving edge sensitivities."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
from tests.test_accuracy import models


def test_partial_output_retains_valid_equilibrium():
    chain, _ = models(contrast=1.5)
    probes = dict(rim=ts.Probe("b", "axial", u=1.0), edge=ts.Probe("b", "M22", u=0.5, theta=0.05))
    control = ts.Accuracy(max_pairs=4, motion=0.2, work=0.1, output=0.1)
    state = chain.solve(
        ts.Case(name="pull", axial_force=1e4), geometry="linear", probes=probes, accuracy=control
    )
    proof = state.convergence
    assert proof.resolved and not proof.complete
    assert proof.quantity("rim")["status"] == "resolved"
    assert proof.quantity("edge")["status"] == "edge_transition"
    assert proof.quantity("unused")["status"] == "unchecked"
    assert proof.outputs().height == 4
    assert proof.history[-1]["basis"]["columns"] == state.model.width
    assert proof.quantity("rim")["estimate"] == probes["rim"](state)


def test_rotation_preserves_paired_force_and_work():
    chain, _ = models(contrast=1.5)
    shell = chain.assembly.parts["b"]
    load = ts.Case(name="pull", axial_force=1e4)
    checks = []
    for angle in (0.0, np.deg2rad(0.44)):
        b = chain.with_regions({"b": (replace(shell.regions[0], angle=angle),)})
        state = b.solve(load, accuracy=ts.Accuracy(max_pairs=2), geometry="linear")
        row = state.convergence.history[-1]
        checks.append([row[key] for key in ("force", "work", "motion")])
    np.testing.assert_allclose(*checks, rtol=2e-5, atol=1e-11)


def test_moving_width_derivative_by_independent_replay():
    chain, _ = models(contrast=1.5)
    m = chain.fourier(orders=(0, 3, 6), enrichment="fixed")
    case = ts.Case(name="pull", axial_force=1e4)

    def solve(model):
        return model.solve(case, geometry="linear")

    probe = ts.Probe("b", "axial", u=1.0)
    k = "b.seam.width"
    g = solve(m).linearize({"rim": probe}, wrt=[k])
    h = 1e-4
    y = [probe(solve(m.resize({k: m.dimensions[k] + d}))) for d in (-h, h)]
    assert g.gradient("rim")[k] == pytest.approx((y[1] - y[0]) / (2 * h), rel=1e-4)


def test_an_edge_does_not_hide_numerical_drift():
    from tensyl.shells.analysis._sizing import compare

    result = compare(99.0, 70.0, 0.005, 0.0, "settled", edge=True)
    assert result["quality"] == "estimate" and result["edge_transition"]
    assert result["numerical"] == "changing"
    assert result["change"] == 29.0
    assert compare(1, 1, 0.005, 0, "settled", switched=True)["reason"] == "peak_switch"
    assert compare(1, 1, 0.005, 0, "settled", sampling=0.1)["reason"] == "sampling"
    assert compare(1, 1, 0.005, 0, "settled", cross_change=0.1)["reason"] == "changing"


def test_a_stable_reading_can_survive_a_strict_motion_warning():
    # This drawing's correction decreases at the same end coordinate on both bases.
    chain, _ = models(contrast=2.0)
    probe = ts.Probe("b", "axial", u=1.0)
    opts = ts.Accuracy(max_pairs=8, motion=1e-3, force=0.5, work=0.1, output=0.1)
    s = chain.solve(
        ts.Case(name="pull", axial_force=1e4),
        geometry="linear",
        probes={"rim": probe},
        accuracy=opts,
    )
    proof = s.convergence
    assert not proof.resolved
    assert proof.quantity("rim")["quality"] == "settled"
    assert proof.quantity("unused")["quality"] == "unavailable"
    assert proof.quantity("rim")["estimate"] == probe(s)
    with pytest.raises(ValueError, match="Resolve the equilibrium"):
        s.linearize({"rim": probe})


@pytest.mark.parametrize("joined", [False, True])
def test_strength_uses_prior_local_field_on_the_same_grid(joined):
    from tests.test_pads import sleeve

    if joined:
        model, action = sleeve(0.3)
        args = dict(loads=[action])
    else:
        model, _ = models(contrast=1.2)
        args = dict(case=ts.Case(name="pull", axial_force=1e4))
    state = model.solve(accuracy=ts.Accuracy(max_pairs=4), geometry="linear", **args)
    prior = state.convergence.history[-2]
    if joined:
        fixed = model.fourier(prior["orders"], enrichment="auto", loads=[action])
    else:
        fixed = model.fourier(orders=prior["orders"], enrichment="auto")
    assert fixed.space.record() == prior["basis"]
    independent = fixed.solve(geometry="linear", **args)
    # Default comparison uses the grid determined by the finer basis.
    angles = max(32, 16 * max(state.model.orders) // state.model.repeats)
    a = state.strength()
    b = independent.strength(angles=angles)
    assert a.height == b.height
    np.testing.assert_allclose(a["previous"], b["value"], rtol=2e-8, atol=1e-6)
    assert set(a["quality"]) <= {"settled", "estimate"}
    assert a["previous_orders"][0].to_list() == prior["orders"]
    assert a.equals(state.strength())
    space, local = state.convergence._previous
    assert space.orders == tuple(prior["orders"])
    assert local.flags.owndata


def test_absent_rib_profile_leaves_the_line_force_available():
    template, _ = models()
    # Leave the Poisson contraction free so a membrane solution is admissible.
    model = template.assembly.prepare(
        start=ts.Edge(axial=True, circumferential=True), end=ts.Edge()
    )
    probes = dict(
        line=ts.Probe("b", "N11", u=0.5, region="acreage", theta=0.5),
        rib=ts.Peak("b", "axial_stress", region="acreage"),
    )
    sweep = model.designs(
        {"b": ts.SkinSweep(model.assembly.parts["b"].section.wall, thickness=[0.02])}
    )
    table = sweep.solve(
        ts.Case(name="pull", axial_force=1e4),
        probes=probes,
        accuracy=ts.Accuracy(max_pairs=4),
        absolute={"line": 0.1},
    )
    row = table.row(0, named=True)
    assert row["rib"] is None and row["rib.quality"] == "unavailable"
    assert "cell" in row["rib.diagnostic"]
    assert row["line.quality"] == "settled" and row["line.absolute"] == 0.1
    # The homogeneous shell carries the axial force over the full perimeter.
    assert row["line"] == pytest.approx(1e4 / (2 * np.pi), rel=1e-4)
    with pytest.raises(ValueError, match="collides"):
        sweep.solve(ts.Case(name="pull"), probes={"force": probes["line"]})


def test_a_tied_peak_can_exchange_ends_but_a_new_warning_needs_evidence():
    from tensyl.shells.analysis._sizing import pair_reason
    from tensyl.shells.analysis.accuracy import _motion_site

    base, _ = models()
    model = base.fourier(orders=(0, 3))

    def record(orders, values):
        amplitudes = np.zeros(len(base._scale))
        amplitudes[[3, 9, 15]] = values
        site = _motion_site(
            model,
            {"assembly": np.arange(len(amplitudes))},
            np.ones_like(amplitudes),
            0.0,
            amplitudes,
            base._scale,
        )
        return dict(predicted=site, force=0.0, work=0.0, orders=orders)

    coarse = record([0, 3], [0.04, 0.01, 0.04 - 1e-13])
    assert coarse["predicted"]["tied_indices"] == [15]
    for values, reason in [
        ([0.01, 0.01, 0.02], "settled"),
        ([0.01, 0.02, 0.01], "fresh_warning"),
        ([0.01, 0.01, 0.05], "fresh_warning"),
    ]:
        assert pair_reason(record([0, 3, 6], values), coarse, ts.Accuracy()) == reason
