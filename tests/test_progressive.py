"""A sweep keeps failures and cannot turn a sampled limit into a capacity."""

import pytest

import tensyl as ts

pytest.importorskip("jax")
from tests.test_accuracy import models
from tests.test_stage_capability import fixture


def test_reorder_pending_and_independent_outputs():
    chain, _ = models(contrast=1.2)
    sweep = chain.designs(
        {"b": ts.SkinSweep(chain.assembly.parts["b"].section.wall, thickness=[0.02, -0.01, 0.022])}
    )
    probes = dict(rim=ts.Probe("b", "axial", u=1.0), edge=ts.Probe("b", "M22", u=0.5, theta=0.05))
    case = ts.Case(name="pull", axial_force=1.0e4)
    levels = [ts.Accuracy(max_pairs=k, motion=0.2, work=0.1, output=0.1) for k in (2, 4)]
    opts = dict(probes=probes, constraints={"rim": (0.0, 1.0)}, levels=levels)
    result = sweep.progressive(case, candidates=[2, 1, 0], size=1, **opts)
    assert result.summary["candidate"].to_list() == [2, 1, 0]
    assert result.summary["decision"].to_list() == ["verified", "invalid", "verified"]
    assert result.best == result.winner == 0
    assert result.history.height == 5
    assert result.history["edge.status"][-1] == "edge_transition"
    limited = sweep.progressive(case, budget=3, **opts)
    assert limited.best is limited.winner is None
    assert limited.provisional == 0
    assert limited.history["rim.upper"][0] == "pending"
    assert result.history["rim.lower"][-1] == "pass"
    assert result.history["rim.quality"][-1] == "settled"
    assert limited.summary["decision"].to_list() == ["pending", "invalid", "pending"]
    mandatory = sweep.progressive(
        case, levels=levels, probes=probes, constraints={"edge": (-1.0, 1.0)}
    )
    assert mandatory.best is mandatory.winner is None


def test_requirement_is_enough_for_mass_but_not_capacity_ranking():
    m, test = fixture(elements=4)
    metal = ts.IsotropicMaterial(70e9, 0.3, density=2700)
    sweep = m.designs(
        {"cap": ts.SkinSweep(ts.Skin(thickness=0.002, material=metal), thickness=[0.002, 0.003])}
    )
    opts = dict(test=test, levels=[ts.Accuracy(max_order=4)], steps=1)
    result = sweep.progressive(required=-1e4, **opts)
    assert result.history["bound"].to_list() == [-1e4, -1e4]
    assert result.history["capacity"].null_count() == 2
    assert result.winner == result.best == 0
    assert len(result.history["path_evidence"][0]) == 2
    with pytest.raises(ValueError, match="requirement"):
        sweep.progressive(required=1e4, objective="capacity", maximize=True, **opts)
    ranked = sweep.progressive(
        required=-1e4, objective="capacity", maximize=True, candidates=[0], **opts
    )
    assert ranked.history["requirement"][0] == "pass"
    assert ranked.history["capacity"][0] > 1e4 and ranked.history["bound"][0] is None
    assert all(r["bracket"] is not None for r in ranked.history["path_evidence"][0])
    close = sweep.progressive(required=-1e4, comparison_atol=100.0, **opts)
    assert close.winner is None and close.best == 0
    assert not close.comparisons["separated"][0]
    assert close.provisional == 0
    assert ranked.history["test_quality"][0] == "settled"
    assert ranked.history["trial_orders"][0].to_list() == list(range(5))


def test_repeated_basis_does_not_resolve_a_comparison():
    chain, _ = models(contrast=1.2)
    sweep = chain.designs(
        {"b": ts.SkinSweep(chain.assembly.parts["b"].section.wall, thickness=[0.02, 0.022])}
    )
    # Increasing the limit on pairs cannot help at the same governing cutoff.
    levels = [
        ts.Accuracy(max_order=12, max_pairs=k, motion=0.2, work=0.1, output=0.02) for k in (4, 6)
    ]
    result = sweep.progressive(
        ts.Case(name="pull", axial_force=1.0e4),
        probes={"rim": ts.Probe("b", "axial", u=1.0)},
        objective="rim",
        levels=levels,
    )
    assert result.best is not None and result.winner is None
    assert not result.comparisons["stable"][-1]
    assert result.comparisons["change"][-1] == pytest.approx(0.0, abs=1e-14)


def test_stage_without_distance_to_instability_keeps_a_provisional_best():
    _, stage = models(contrast=1.25)
    sweep = stage.designs(
        {"b": ts.SkinSweep(stage.assembly.parts["b"].section.wall, thickness=[0.02])}
    )
    result = sweep.progressive(
        test=ts.Action("b.end", axial=-1e6),
        required=-1e5,
        levels=[ts.Accuracy(max_order=6, motion=0.2, work=0.01)],
        steps=1,
    )
    assert result.provisional == 0
    assert result.best is result.winner is None
    row = result.history.row(0, named=True)
    assert row["tested_bound"] == -1e5
    assert row["test_reason"] == "tested_limit"
    assert row["capacity"] is row["test_estimate"] is None


@pytest.mark.parametrize(
    "old,value,target,expect",
    [
        (9952, 9992, 10000, "pending"),
        (10048, 10008, 10000, "pending"),
        (9991, 9992, 10000, "pass"),
        (10009, 10008, 10000, "fail"),
        (1, 1, 1, "pending"),
        (0.1, 0.2, 1000, "pass"),
    ],
)
def test_little_margin_requires_little_movement(old, value, target, expect):
    from tensyl.shells.analysis._sizing import compare, service_decision

    proof = compare(value, old, 0.005, 0.0, "settled")
    if old == 0.1:
        assert proof["quality"] == "estimate"
    row = {"reading": value, "reading.absolute": 0, **{"reading." + k: v for k, v in proof.items()}}
    assert service_decision(row, "reading", -1, target, 0.005) == expect
    row["reading.reason"] = "edge_transition"
    assert service_decision(row, "reading", -1, target, 0.005) == "pending"


def test_comparison_rejects_a_tie_and_a_common_shift():
    from tensyl.shells.analysis._sizing import separation

    assert separation((10, 10), (10, 10), 0, 0.005) == (True, False, 0)
    # The 8-unit gap is stable, but each reading moved one unit.
    assert separation((9990, 9998), (9989, 9997), 0, 0.005) == (True, False, 10)


def test_an_exact_mass_tie_does_not_spend_a_third_level():
    model, _ = models()
    sweep = model.designs(
        {"b": ts.SkinSweep(model.assembly.parts["b"].section.wall, thickness=[0.02, 0.02])}
    )
    check = sweep.progressive(
        ts.Case(name="pull", axial_force=1.0e4),
        probes={"rim": ts.Probe("b", "axial", u=1.0)},
        constraints={"rim": (0, 1)},
        levels=[ts.Accuracy(max_pairs=k) for k in (2, 4, 8)],
    )
    assert check.best == check.provisional == 0 and check.winner is None
    assert check.history.height == 4
    assert check.history["level"].max() == 1
