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
