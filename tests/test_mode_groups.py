"""Count loss directions at a sizing load and compare the complete first group."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")

from tensyl.shells.analysis import cluster
from tensyl.shells.solve import spectrum


def test_count_and_residuals_against_known_group():
    rng = np.random.default_rng(86)
    roots = np.r_[-0.501, -0.5, -0.5, -0.491, np.linspace(-0.3, 0.6, 40)]
    # Diagonal example with an exact repeated eigenvalue, permuted and scaled.
    order = rng.permutation(len(roots))
    K = np.geomspace(1e-4, 1e4, len(roots))[None, :]
    G = K * roots[order]
    gap = 1 / 0.495
    assert spectrum.screen(G, K, gap) == 3
    group = spectrum.through_gap(G, K, gap)
    assert group.bound < roots[0]
    np.testing.assert_allclose(group.values, roots[:4], atol=1e-9)
    np.testing.assert_allclose((group.vectors * K) @ group.vectors.T, np.eye(4), atol=1e-9)
    assert max(group.errors) < 1e-8
    assert len(spectrum.through_gap(G, K, 1).vectors) == 1
    with pytest.raises(ArithmeticError, match="Extend"):
        spectrum.through_gap(G, K, gap, limit=2)
    with pytest.raises(ArithmeticError, match="Indeterminate"):
        spectrum.screen(G, K, 2)
    with pytest.raises(ArithmeticError, match="positive definite"):
        spectrum.screen(G, -K, gap)


def test_count_rejects_missed_or_duplicate_vectors(monkeypatch):
    K = np.ones((1, 30))
    G = np.linspace(-0.5, -0.21, 30)[None, :]
    for indices in ([0, 2, 3], [0, 0, 2]):
        monkeypatch.setattr(spectrum, "_extract", lambda *_, indices=indices: np.eye(30)[indices])
        with pytest.raises(ArithmeticError, match="dependent|inertia"):
            spectrum.through_gap(G, K, 1 / 0.485)


@pytest.fixture(scope="module")
def study():
    with pytest.MonkeyPatch.context() as paths:
        paths.syspath_prepend(str(Path(__file__).parents[1]))
        yield import_module("benchmarks.wavelet.groups")


def test_unresolved_preload_or_missing_family_cannot_pass(study, monkeypatch):
    base = study.drawing(study.Case(elements=4))
    model = base.fourier((0, 6), enrichment=study.PAIRED)
    state = model.solve(study.INCREMENT, geometry="linear")
    with pytest.raises(ArithmeticError, match="Rebalance"):
        cluster.at_load(state, range(19), 2.68, equilibrium_tolerance=1e-12)
    spaces = cluster._spaces(state, tuple(range(7)), None)
    spaces[2].pop(2)
    monkeypatch.setattr(cluster, "_spaces", lambda *_: spaces)
    with pytest.raises(ArithmeticError, match="Missing phase"):
        cluster.at_load(state, range(7), 2.68)


def test_exchanged_modes_include_conjugates_and_a_witness(study):
    case = study.Case("outward", 1, 8.0, 0.18, 1.0)
    result = study.audit(case)
    assert result["multiplicity"] == 12
    assert result["min_squared_cosine"] >= 0.99
    for phase, n in zip(result["phases"], [2, 4, 4, 2], strict=True):
        assert phase["real"] == n
        assert phase["kip"][-2] < 2338 < phase["kip"][-1]


def test_extend_overlapping_windows_across_meshes(monkeypatch):
    from types import SimpleNamespace

    # Each mesh supplies one of two links in the chain. The first
    # omitted direction appears only after a common wider count.
    class Trial:
        def __init__(self, *loads):
            self.loads = np.array(loads)

        def linear_buckling(self, *, orders):
            a = self.loads[0]
            return SimpleNamespace(factor_interval=(a - 1e-8, a))

    def audit(trial, orders, factor, *, limit, extract):
        count = np.count_nonzero(trial.loads < factor)
        if count > limit:
            raise ArithmeticError("Extend the mode search.")
        s = SimpleNamespace(values=-1 / trial.loads[: count + 1], errors=np.zeros(count + 1))
        return {0: SimpleNamespace(spectrum=s, count=count)}

    monkeypatch.setattr(cluster, "at_load", audit)
    a = Trial(1.0, 1.0018, 1.0052, 2)
    b = Trial(1.0001, 1.0035, 2)
    group = cluster.first_group((a, range(2)), (b, range(2)))
    assert len(group.shifts) == 4
    assert group.counts == ({0: 3}, {0: 2})
    with pytest.raises(ArithmeticError, match="Extend"):
        cluster.first_group((a, range(2)), (b, range(2)), limit=2)
    with pytest.raises(ArithmeticError, match="do not overlap"):
        cluster.first_group((a, range(2)), (Trial(1.004, 2), range(2)))


def test_meridian_group_work_and_half_wave(study):
    meridian = import_module("benchmarks.wavelet.meridian")
    result = meridian.compare(study.Case(), 48)
    assert result["min_squared_cosine"] > 0.99
    for mesh in ("coarse", "refined"):
        (group,) = result[mesh]
        assert group["phase"] == 0 and group["real"] == 2
        np.testing.assert_allclose(group["elastic"], 1, rtol=2e-6)
        assert min(group["bending"]) > 0
        assert 30 < group["half_wave_in"][0] < 40


def test_full_circle_matches_sector_without_cyclic_constraints(study):
    circle = import_module("benchmarks.wavelet.circle")
    case = study.Case(elements=4)
    bar = study.Barrel(case)
    reference = study.solve(bar, study.Space("split", degrees=(6, 14)))
    widths = circle.WIDTHS["repeated"]
    full = circle.split(case, widths, (6, 14), angle=0.233, extra=4)
    assert full["kip"] == pytest.approx(reference.metrics["kip"], rel=1e-7)
    assert full["shortening"] == pytest.approx(reference.metrics["shortening"], rel=1e-8)
    assert max(full["land_kip"]) - min(full["land_kip"]) < 1e-8
    assert full["lower_kip"] < full["kip"]
    with pytest.raises(ValueError, match="positive panel"):
        circle.partition(1.0, widths, 0.0, (6, 14))


def test_full_circle_split_and_fitted_shapes(study):
    circle = import_module("benchmarks.wavelet.circle")
    result = circle.compare("single", 3004, (4, 10), order=18)
    assert result["real"] == 1
    assert result["min_squared_cosine"] >= 0.99
    assert result["motion_error"] < 0.005
    for key in ("split_kip", "common_kip"):
        assert result[key][0] < 3004 < result[key][1]


def test_speed_comparison_rejects_failed_force_and_incomplete_trials(study):
    score = import_module("benchmarks.wavelet.circle_score")
    data = [r for r in score.rows("circle/timing")[1:] if r["drawing"] == "altered"]
    groups = [
        r
        for r in score.rows("circle/groups") + score.rows("circle/cheaper")
        if r["drawing"] == "altered"
    ]
    with pytest.raises(ValueError, match="Incomplete"):
        score.summary(data[:-1], groups)
    stats = score.summary(data, groups)
    assert stats["common"]["passed"]
    assert len(stats["common"]["warm"]) == 20
    next(r for r in data if r["name"] == "common" and r["repeat"] == 9)["section_kip"] = -999.998
    assert score.decision(score.summary(data, groups)) is None
    groups[0]["split_kip"].pop()
    with pytest.raises(ValueError, match="witness"):
        score.summary(data, groups)


@pytest.mark.parametrize("drawing", ["single", "altered", "inward", "outward"])
def test_assembly_speed_requires_a_complete_group_and_force_record(study, drawing):
    score = import_module("benchmarks.wavelet.assembly_score")
    data = [r for r in score.rows("assembly/timing")[1:] if r["drawing"] == drawing]
    groups = [r for r in score.rows("assembly/groups") if r["drawing"] == drawing]
    stats = score.summary(drawing, data, groups)
    assert stats["common"]["passed"]
    assert len(stats["common"]["warm"]) == 20
    assert not stats["split4x8"]["passed"]
    if drawing == "altered":
        # A passing load and global subspace hide a local motion error.
        assert stats["split4x9"]["error_ppm"] < 1000
        assert stats["split4x9"]["motion_error"] > 0.005
        assert not stats["split4x9"]["passed"]
    with pytest.raises(ValueError, match="duplicate timing"):
        score.summary(drawing, data + data[:1], groups)
    with pytest.raises(ValueError, match="group comparison"):
        score.summary(drawing, data, groups[:-1])
    trial = next(r for r in data if r["name"] == "common" and r["repeat"] == 17)
    trial["section_kip"] = -999.998
    assert score.decision(score.summary(drawing, data, groups)) is None
    trial["fit"]["reach"] = 0.25
    with pytest.raises(ValueError, match="enrichment"):
        score.summary(drawing, data, groups)
