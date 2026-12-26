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
    monkeypatch.setattr(cluster, "_spaces", lambda *_, **kwargs: spaces)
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
@pytest.mark.parametrize("suite", ["assembly", "mirror"])
def test_assembly_speed_requires_a_complete_group_and_force_record(study, drawing, suite):
    score = import_module("benchmarks.wavelet.assembly_score")
    data = [r for r in score.rows(f"{suite}/timing")[1:] if r["drawing"] == drawing]
    groups = [r for r in score.rows(f"{suite}/groups") if r["drawing"] == drawing]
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


@pytest.mark.parametrize("reflect", [False, True])
def test_rebalanced_window_needs_a_bound_in_every_phase(study, reflect):
    from dataclasses import replace

    from tensyl.shells.analysis.linear_guard import check_window
    from tensyl.shells.system.compact import Fit

    case = study.Case(elements=4)
    base = study.drawing(case)

    def state(n):
        model = base.fourier(range(0, n + 1, 6), enrichment=Fit(reflect=reflect))
        return model.solve(study.INCREMENT, geometry="linear")

    old = state(18).linear_buckling(orders=range(19))
    fresh = state(24)
    orders = range(25)
    direct = fresh.linear_buckling(orders=orders)
    assert direct.factor_interval and old.factor_interval
    result = check_window(fresh, orders, old, tolerance=0.01)
    assert result.passed and result.phases == (0, 1, 2, 3)
    assert result.lower < direct.factor <= result.witness * (1 + 1e-8)
    assert result.witness <= result.upper
    high = replace(old, reciprocal=old.reciprocal * 0.8)
    assert check_window(fresh, orders, high).reason == "lower_unresolved"
    low = replace(old, reciprocal=old.reciprocal * 1.1, bound=old.bound * 1.1)
    assert check_window(fresh, orders, low).reason == "upper_unresolved"
    no_motion = replace(old, _amplitude=np.zeros_like(old._amplitude))
    assert not check_window(fresh, orders, no_motion, tolerance=0.01).passed
    with pytest.raises(ValueError, match="bounded candidate"):
        check_window(fresh, orders, replace(old, bound=None))
    with pytest.raises(ValueError, match="every order"):
        check_window(fresh, (0, 6, 12, 18, 24), old)
    with pytest.raises(ArithmeticError, match="Rebalance"):
        check_window(fresh, orders, old, equilibrium_tolerance=0)


def test_shifted_correction_recovers_the_upper_witness():
    from scipy.linalg import cholesky_banded

    K = np.ones((1, 2))
    G = np.array([[-1.0, -0.2]])
    L = cholesky_banded(K + 0.99 * G, lower=True)
    # Initial quotient 5/3 lies above the window. One shifted step suffices.
    root, steps = spectrum.upper_witness(G, K, L, np.ones(2), 1.01)
    assert steps == 1 and 1 < root < 1.01
    assert spectrum.upper_witness(G, K, L, np.array([0.0, 1.0]), 1.01)[0] is None
    assert spectrum.upper_witness(G, K, L, np.array([1.0, 0.0]), 1.0)[0] is None


@pytest.mark.parametrize("wide", [False, True])
def test_cubic_load_needs_two_fresh_checks_and_balanced_sections(study, wide):
    windows = import_module("benchmarks.wavelet.windows")
    case = windows.Case("outward", 2, 8, 0.18, 1) if wide else windows.Case()
    result = windows.search(case)
    trial, middle, final = result["history"]
    assert [r["order"] for r in result["history"]] == [18, 24, 36]
    if wide:
        assert trial["kip"] > 4600
        assert result["reason"] == "meridian_unresolved" and result["selected"] is None
        assert not final["force_ok"]
        assert final["kip"] == pytest.approx(3860.157, abs=0.002)
        for row in (middle, final):
            assert row["window"]["failed_phase"] == 0
    else:
        assert result["reason"] == "within_window" and result["selected"] == 18
        for row in (middle, final):
            assert row["window"]["phases"] == (0, 1, 2, 3)
            assert row["window"]["reason"] == "bounded"
            assert row["force_ok"] and row["reading_change"] <= 0.005
            assert "search_s" not in row


def test_window_sweep_rejects_every_missed_load(study):
    from collections import Counter

    windows = import_module("benchmarks.wavelet.windows")
    rows = windows.rows("assembly/windows")
    refs = {windows.key(r): r for r in windows.rows("common/common")}
    assert len(rows) == len(refs) == 70
    assert {windows.key(r) for r in rows} == set(refs)
    assert Counter(r["reason"] for r in rows) == {
        "within_window": 35,
        "wider_search": 28,
        "meridian_unresolved": 7,
    }
    missed = 0
    for result in rows:
        trial, middle, last = result["history"]
        ref = refs[windows.key(result)]
        miss = abs(trial["kip"] / ref["split_kip"] - 1) > 0.001
        missed += miss
        for row in (middle, last):
            assert (row["window"]["reason"] == "lower_unresolved") == miss
        if result["selected"] is None:
            assert not last["force_ok"]
            continue
        chosen = trial if result["selected"] == 18 else last
        assert chosen["force_ok"]
        assert abs(chosen["kip"] / ref["split_kip"] - 1) <= 0.001
        assert abs(chosen["pickup"] / ref["split_pickup"] - 1) <= 0.005
    assert missed == 30


def test_every_rejected_trial_got_two_wider_polynomial_checks(study):
    windows = import_module("benchmarks.wavelet.windows")
    rejected = {windows.key(r): r for r in windows.rows("assembly/windows") if r["selected"] != 18}
    checked = windows.rows("assembly/fallback")
    assert len(rejected) == len(checked) == 35
    assert {windows.key(r) for r in checked} == set(rejected)
    for r in checked:
        previous = rejected[windows.key(r)]
        assert r["elements"] == (48 if previous["selected"] is None else 24)
        assert r["selected"] == 36 and r["reason"] == "within_window"
        assert [t["order"] for t in r["history"]] == [36, 42, 48]
        assert all(t["force_ok"] and not t["fit"]["details"] for t in r["history"])
        assert all(t["window"]["reason"] == "bounded" for t in r["history"][1:])
        assert abs(r["history"][0]["kip"] / r["reference"]["kip"] - 1) <= 0.001
        assert r["pickup_error"] <= 0.005


def test_length_sweep_checks_both_directions_and_retains_failed_meshes(study):
    from collections import Counter

    sweep = import_module("benchmarks.wavelet.length")
    original = sweep.rows("assembly/length")
    retry = sweep.rows("assembly/retry")
    assert len({sweep.key(r) for r in original}) == len(original) == 70
    missed = {sweep.key(r) for r in original if r["factor"] is None}
    assert len(missed) == len(retry) == 4 and missed == {sweep.key(r) for r in retry}
    final = [r for r in original if r["factor"] is not None] + retry
    assert Counter(r["history"][-1]["elements"] for r in final) == {96: 64, 192: 4, 384: 2}
    for r in final:
        assert r["reason"] == "compared"
        last = r["history"][-1]
        assert r["factor"] == last["factor"] and r["factor"] > 0
        high = [t for t in r["history"] if t["order"] == last["order"]]
        assert len(high) >= 3
        for level in high[-2:]:
            assert level["meridian"]["passed"]
            assert level["section"]["force_error"] <= 1e-6
            steps = [t for t in r["history"] if t["level"] == level["level"]]
            assert len(steps) >= 3 and all(t["angular"]["passed"] for t in steps[-2:])
            assert all(not t["fit"]["details"] for t in steps)


def test_length_first_archive_retains_six_comparisons_and_all_drawings(study, monkeypatch):
    sweep = import_module("benchmarks.wavelet.length")
    summary = sweep.audit()
    assert summary["drawings"] == 70
    assert summary["previous"] == 666 and summary["automatic"] == 510
    assert summary["max_load_change_kip"] < 1e-6
    assert summary["max_reading_change"] < 1e-10
    assert summary["max_force_error"] <= 1e-6
    rows = sweep.rows
    data = rows("mirror/length")
    monkeypatch.setattr(sweep, "rows", lambda name: data if name == "mirror/length" else rows(name))
    # The last solve is a lower cutoff. A missing guard there matters
    # just as much as one on the highest-order accepted row.
    data[0]["history"][-1]["angular"]["passed"] = False
    with pytest.raises(ValueError, match="angular comparison"):
        sweep.audit()
    data.pop()
    with pytest.raises(ValueError, match="per development drawing"):
        sweep.audit()


def test_group_archive_checks_both_meridians_and_the_witness(study):
    meridian = import_module("benchmarks.wavelet.meridian")
    expected = {case: (fine, order) for case, fine, order in meridian.accepted_meshes()}
    groups = meridian.rows("mirror/modes")
    loads = {meridian.key(r): r for r in meridian.rows("mirror/length")}
    assert len(groups) == len(expected) == len(loads) == 70
    for row in groups:
        key = meridian.key(row)
        case = study.Case(*key, elements=row["elements"])
        assert expected.pop(case) == (row["finer"], row["order"])
        assert 0.99 <= row["min_squared_cosine"] <= 1 + 1e-12
        shift = row["shifts_kip"][-1]
        for side, elements in (("coarse", case.elements), ("refined", row["finer"])):
            found = row[side]
            first = min(g["kip"][0] for g in found)
            (record,) = [
                t
                for t in loads[key]["history"]
                if t["order"] == row["order"] and t["elements"] == elements
            ]
            assert first == pytest.approx(1000 * record["factor"], rel=1e-7)
            for group in found:
                copies = 2 if group["phase"] in (1, 2) else 1
                n = len(group["kip"]) - 1
                assert 0 < n * copies == group["real"]
                assert group["kip"][-2] < shift < group["kip"][-1]
                assert (
                    len(group["elastic"])
                    == len(group["bending"])
                    == len(group["half_wave_in"])
                    == n
                )
                np.testing.assert_allclose(group["elastic"], 1.0, atol=2e-6, rtol=0)
                assert min(group["bending"]) > 0 and min(group["half_wave_in"]) > 0

        coarse = [(g["phase"], g["real"]) for g in row["coarse"]]
        assert coarse == [(g["phase"], g["real"]) for g in row["refined"]]


def test_sector_comparison_and_sizing_count_after_assembly_changes(study):
    from benchmarks.wavelet.review import key, rows

    trials = rows("mirror/sector")
    assert len(trials) == len(set(map(key, trials))) == 70
    assert set(map(key, trials)) == set(map(key, rows("mirror/length")))
    for row in trials:
        assert row["elements"] == 24 and row["degrees"] == [10, 28]
        assert 0.99 <= row["min_squared_cosine"] <= 1 + 1e-12
        assert len(row["phases"]) == len(row["split_counts"]) == 4
        for k, count in enumerate(row["split_counts"]):
            phase = row["phases"][k]
            assert phase["phase"] == k and phase["real"] == (1, 2, 2, 1)[k] * count
            assert sum(v < row["gap_kip"] for v in row["split_kip"][k]) == count
            assert len(phase["kip"]) == count + 1 and phase["kip"][-1] > row["gap_kip"]
            assert not count or phase["kip"][-2] < row["gap_kip"]
    gauges = rows("mirror/gauges")
    assert len(gauges) == 4
    assert {(r["elements"], r["thickness"]) for r in gauges} == {
        (e, t) for e in (24, 96) for t in (0.300, 0.325)
    }
    for row in gauges:
        assert row["kip"] == 2680 and sorted(row["real_counts"]) == ["0", "1", "2", "3"]
        assert sum(row["real_counts"].values()) == (2 if row["thickness"] == 0.3 else 0)


@pytest.mark.parametrize("miss, phase", [(2, 0), (6, 3)])
def test_lower_window_must_cover_the_other_parity(study, monkeypatch, miss, phase):
    from tensyl.shells.analysis import linear_guard
    from tensyl.shells.system.compact import Fit

    base = study.drawing(study.Case(elements=4))
    model = base.fourier(range(0, 19, 6), enrichment=Fit(reflect=True))
    state = model.solve(study.INCREMENT, geometry="linear")
    candidate = state.linear_buckling(orders=range(19))
    calls = 0

    def inconclusive(G, K, lower):
        nonlocal calls
        calls += 1
        return None if calls == miss else spectrum.lower_factor(G, K, lower)

    monkeypatch.setattr(linear_guard, "lower_factor", inconclusive)
    result = linear_guard.check_window(state, range(19), candidate)
    assert calls == miss and result.reason == "lower_unresolved"
    assert result.failed_phase == phase and result.phases == tuple(range(phase))
