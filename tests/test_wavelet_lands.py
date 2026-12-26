"""Numerical contracts for the six-land research calculation."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")


@pytest.fixture(scope="module")
def lab():
    # The study stays outside the installed package.
    with pytest.MonkeyPatch.context() as paths:
        paths.syspath_prepend(str(Path(__file__).parents[1]))
        yield import_module("benchmarks.wavelet.study")


def test_cardinal_pair_and_refinement_tree(lab):
    from benchmarks.wavelet.space import detail

    e = 0.02
    x = e * np.array([-1.5, -1.0, 0.0, 1.0, 1.5])
    a = detail(x, e, 0, (0, 0, 0))
    np.testing.assert_array_equal(a[[0, 1, 3, 4], :2], 0.0)
    np.testing.assert_allclose(a[2, :2], [[1, 0], [0, 1j / e]])
    with pytest.raises(ValueError, match="parent"):
        lab.Space("wave", cells=((0, 2, 0),))
    root = lab.Space("wave").add([(1, 0, 0), (1, 1, 0)])
    assert set(root.candidates(3)) == {(0, 0, 0), (1, 2, 0), (1, 2, 1), (2, 0, 0)}
    with pytest.raises(ValueError, match="Duplicate"):
        root.add([(1, 1, 0)])


@pytest.mark.parametrize("k", range(4))
def test_detail_derivatives_reflection_and_phase(lab, k):
    from benchmarks.wavelet.space import PERIOD, raw

    space = lab.Space("wave", 12, ((0, 0, 0), (1, 0, 0), (1, 1, 0), (2, 0, 0), (2, 1, 0)))
    e = 0.02

    def jets(t):
        return raw(np.r_[-t[::-1], t], e, k, space)[len(t) :]

    x = np.array([0.004, 0.013, 0.022, 0.036, 0.15, 0.29, 0.5])
    a = jets(x)
    h = 1e-7
    difference = (jets(x + h) - jets(x - h)) / (2 * h)
    np.testing.assert_allclose(difference[:, :2], a[:, 1:], rtol=5e-8, atol=1e-7)
    np.testing.assert_allclose(jets(x + PERIOD), a * np.exp(1j * k * PERIOD), rtol=1e-10, atol=1e-9)
    np.testing.assert_allclose(jets(-x), a.conj() * np.array([1, -1, 1])[None, :, None], atol=2e-10)


@pytest.mark.parametrize("k", range(4))
def test_fitted_support_and_one_sided_slopes(lab, k):
    from benchmarks.wavelet.space import PERIOD, Fitted, quadrature, raw

    e = 0.035
    trial = Fitted("sharp", 36, degrees=(6, 7), reach=0.25, project=True)
    outer = e + trial.reach * (PERIOD / 2 - e)
    theta, w = quadrature(trial, e)
    assert w[abs(theta) < e].sum() == pytest.approx(2 * e / PERIOD)
    panel = (abs(theta) > e) & (abs(theta) < outer)
    assert w[panel].sum() == pytest.approx(2 * (outer - e) / PERIOD)

    def jets(t):
        return raw(np.r_[-t[::-1], t], e, k, trial)[len(t) :]

    # Three land columns, four per panel edge and the two slope releases.
    x = np.array([e / 2, (e + outer) / 2, (outer + PERIOD / 2) / 2])
    a = jets(x)
    np.testing.assert_allclose(a[0, :, -10:-2], 0)
    np.testing.assert_allclose(a[1, :, -13:-10], 0)
    np.testing.assert_allclose(a[2, :, -13:-2], 0)
    np.testing.assert_allclose(jets(np.array([e, outer]))[:, :2, -13:-2], 0, atol=1e-10)
    h = 1e-7
    deriv = (jets(x + h) - jets(x - h)) / (2 * h)
    np.testing.assert_allclose(deriv[:, :2], a[:, 1:], rtol=2e-7, atol=1e-6)
    np.testing.assert_allclose(jets(x + PERIOD), a * np.exp(1j * k * PERIOD), atol=1e-8)
    limits = jets(e + np.array([-1e-10, 1e-10]))
    assert np.linalg.norm(limits[0, 1, -2:]) > 1
    np.testing.assert_allclose(limits[1, 1, -2:], 0)


def test_fitted_wide_land_with_extra_quadrature(lab):
    from benchmarks.wavelet.peer import WIDE, fitted

    bar = lab.Barrel(WIDE)
    trial = fitted(36)[1]
    state = lab.solve(bar, trial)
    finer = lab.solve(bar, trial, extra=12)
    assert state.metrics["kip"] == pytest.approx(3860.15748, abs=0.001)
    assert state.metrics["reaction_kip"] == pytest.approx(1000)
    assert state.metrics["dofs"] == 24299
    np.testing.assert_allclose(state.loads, finer.loads, rtol=2e-8)
    for family in state.families:
        held = family.fixed.reshape(bar.ne + 1, 6, -1)[bar.ne // 2, :, -2:]
        assert held[2:4].all() and not held[[0, 1, 4, 5]].any()


def test_banded_modes_and_omitted_work(lab):
    from benchmarks.wavelet.adapt import _apply
    from benchmarks.wavelet.pencil import apply_band
    from scipy.linalg import eigh

    def dense(a):
        m = np.diag(a[0])
        for i in range(1, len(a)):
            line = np.diag(a[i, :-i], i)
            m += line + line.T
        return m

    bar = lab.Barrel(lab.Case(elements=4))
    s = lab.solve(bar, lab.Space("wave", 6, ((2, 0, 0),)), count=2)
    f = s.families[0]
    stress = bar.stress(s.q, f.phi, f.theta)
    for k, f in enumerate(s.families):
        G = f.geometric(stress)
        spectrum = eigh(-dense(G), dense(f.K), eigvals_only=True)
        np.testing.assert_allclose(s.loads[k], 1 / spectrum[:-3:-1], rtol=1e-8)
        # Direct virtual work on a random field, independent of angular moments,
        # storage, the eigensolver and the choice of a particular eigenvector.
        q = np.random.default_rng(k).normal(size=len(f.fixed))
        q[f.fixed] = 0.0
        work = _apply(f, f.phi, q, f.theta, stress, 1.25)
        force = np.einsum("eiaj,jik,j->eak", work, f.phi.conj(), f.weights).real
        expected = np.zeros((bar.ne + 1, 6, f.width))
        expected[:-1] += force[:, :6]
        expected[1:] += force[:, 6:]
        expected.ravel()[f.fixed] = 0.0
        np.testing.assert_allclose(
            apply_band(f.K + 1.25 * G, q), expected.ravel(), rtol=2e-9, atol=1e-5
        )


def test_relaxed_preload_score_predicts_added_compliance(lab):
    from benchmarks.wavelet.adapt import scores

    b = lab.Barrel(lab.Case(elements=8))
    s = lab.solve(b, lab.Space("wave", 12))
    candidates = s.space.candidates(1)
    eta = scores(s, candidates, relax=True)
    for cell, value in zip(candidates, eta[:, 0], strict=True):
        fine = lab.solve(b, s.space.add([cell]))
        increase = fine.metrics["shortening"] / s.metrics["shortening"] - 1.0
        assert value**2 == pytest.approx(increase, rel=1e-6, abs=2e-11)


@pytest.mark.parametrize(
    ("kind", "order", "kip"),
    [
        ("plain", 48, 2788.456487),
        ("fixed", 24, 2693.201319),
        ("sharp", 48, 2692.90182),
        ("split", 24, 2692.68455),
    ],
)
def test_earlier_gauge_calculations(lab, kind, order, kip):
    s = lab.solve(lab.Barrel(lab.Case()), lab.Space(kind, order))
    m = s.metrics
    assert m["kip"] == pytest.approx(kip, abs=2e-4)
    assert m["phase"] == 0
    assert m["balance"] < 1.0e-8 and m["eigen_residual"] < 1.0e-7
    assert m["shortening"] > 0 and m["reaction_kip"] == pytest.approx(1000.0)
    if kind == "split":
        assert m["pickup"] == pytest.approx(2.30335604, abs=1e-7)
        assert abs(m["moment_jump"]) < 0.001


def test_selection_retains_unresolved_detail_and_closes_no_gap(lab):
    b = lab.Barrel(lab.Case("outward"))
    a, z = lab.adapt(b, lab.Space("hybrid"), relax=True, passes=2)
    assert a.metrics["next"] == (2, 0, 0)
    assert z.space == lab.EDGE
    assert z.metrics["status"] == "pass_limit"
    assert z.metrics["indicator"] > 1e-4
    assert z.metrics["kip"] < a.metrics["kip"] < 0.98 * 4077.0
    check = lab.solve(b, lab.EDGE, extra=12)
    np.testing.assert_allclose(z.metrics["families"], check.metrics["families"], rtol=2e-8)
    assert lab.compare(z, check)["radial_mac"] > 0.999999


def test_uniform_limit_and_broken_symmetry(lab):
    b = lab.Barrel(lab.Case(uniform=True))
    plain = lab.solve(b, lab.Space("plain"))
    trial = lab.solve(b, lab.EDGE)
    assert trial.metrics["pickup"] == pytest.approx(1.0)
    assert trial.metrics["kip"] == pytest.approx(plain.metrics["kip"], rel=1e-8)
    assert trial.metrics["phase"] == 2
    assert trial.metrics["kip"] < trial.metrics["families"][0]
    thin = lab.solve(lab.Barrel(lab.Case(thickness=0.2)), lab.Space("plain", 48))
    assert thin.metrics["phase"] == 1
    assert thin.metrics["kip"] == pytest.approx(2909.596371, abs=2e-4)


def test_fourier_subtraction_keeps_the_physical_field(lab):
    b = lab.Barrel(lab.Case())
    raw = lab.solve(b, lab.EDGE)
    filtered = lab.solve(b, lab.Space("hybrid", 24, lab.EDGE.cells, project=True))
    assert filtered.metrics["condition"] < raw.metrics["condition"] / 100.0
    np.testing.assert_allclose(raw.metrics["families"], filtered.metrics["families"], rtol=1e-8)
    assert lab.compare(raw, filtered)["m22_rel"] < 1e-7
    high = lab.solve(b, lab.Space("fixed", 96, project=True))
    assert high.metrics["kip"] == pytest.approx(2692.874, abs=0.002)


def test_local_reference_has_one_loaded_translation(lab):
    pytest.importorskip("polars")
    from benchmarks.wavelet.local import local_model, local_solve, restriction

    m = local_model("inward", 24, 0, ne=8)
    c = m.engine.coordinates
    T = restriction(c)
    end = (T @ np.ones(T.shape[1]))[c.lines["wall.end"]]
    np.testing.assert_array_equal(end[:, 0], 1)
    np.testing.assert_array_equal(end[:, 1:], 0)
    result = local_solve(m)
    assert result["reaction_kip"] == pytest.approx(1000.0)
    assert result["kip"] == pytest.approx(2942.749, abs=0.002)


def test_incomplete_reference_stays_in_the_denominator(lab):
    from benchmarks.wavelet.score import key, paired, summary

    a = dict(side="inward", design=1, width=4.0, thickness=0.3, eccentricity=0)
    b = dict(a, thickness=0.325)
    expected = {key(a), key(b)}
    completed = dict(a, error_pct=0.002, radial_mac=0.97)
    failed = dict(b, status="unresolved")
    result = summary([completed, failed], expected)
    assert result["drawings"] == 2 and result["unresolved"] == 1
    assert result["loads"] == 1 and result["shapes"] == 0
    for invalid in ([completed], [completed, completed]):
        with pytest.raises(ValueError, match="drawing"):
            summary(invalid, expected)
    times = dict(unresolved=0, warm=[0.2, 0.5, 0.1], median_s=0.2)
    assert paired(times, times) == (1, 1, 1)
    assert paired(times, dict(times, unresolved=1)) is None


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_graded_narrow_strip_preserves_abd_and_skin_radius(lab, side):
    from dataclasses import replace

    from benchmarks.wavelet.local import INCH, LBF, graded
    from benchmarks.wavelet.rechecks import NARROW

    case = replace(NARROW, side=side, elements=2)
    m = graded(case, 24, 1)
    b = lab.Barrel(case)
    radius = m.reference[0, 0]
    assert radius / INCH == pytest.approx(107.97)
    assert 2 * b.edge * radius == pytest.approx(case.width * INCH)
    # A is force per length, B is force, D is force times length.
    powers = np.repeat([-0.5, 0.5], 3)
    scales = LBF * INCH ** np.add.outer(powers, powers)
    for name, expected in zip(("grid", "stock"), b.abd, strict=True):
        dims = m.sections.dimensions(name, 0.5, radius)
        actual = m.sections.build(name, dims, m.sections.ref)[0].abd
        np.testing.assert_allclose(actual / scales, expected, rtol=1e-12, atol=1e-8)


def test_angular_selection_checks_both_enlargements_before_acceptance(lab, monkeypatch):
    from types import SimpleNamespace

    from benchmarks.wavelet import selection

    def run(factors, budget):
        answers = iter(factors)

        def sample(base, order, fit, u):
            f = next(answers)
            value = f - 1e-6
            mode = SimpleNamespace(
                factor_interval=(value, f),
                families=[SimpleNamespace(phase=k, bound=-1 / value) for k in range(4)],
            )
            return mode, dict(factor=f, pickup=1.0)

        monkeypatch.setattr(selection, "sample", sample)
        return selection.select(lab.Case(elements=2), budget=budget)

    assert run([2, 2.1], 2)["reason"] == "guards_disagree"
    stopped = run([2, 2, 2.1], 3)
    assert stopped["selected"] is None and stopped["reason"] == "solve_limit"
    accepted = run([2, 2, 1.9, 2.1, 1.8, 2], 6)
    assert accepted["selected"] == "stock"
    assert len(accepted["history"][-1]["tests"]) == 2
    assert not selection.passed([dict(passed=True, pickup_error=0.006)])


def test_exchange_with_permuted_constraints(lab):
    from benchmarks.wavelet.exchange import exchange

    results = exchange(lab.Case(elements=4))
    for phases in results.values():
        assert [r["k"] for r in phases] == list(range(4))
        for phase in phases:
            assert phase["permutation"] < 1e-7
            assert -1000 / phase["own"] == pytest.approx(phase["kip"], rel=1e-9)
            # The repeated search can only lower the first Rayleigh load.
            assert phase["exchanged_kip"] <= phase["fixed_kip"] * (1 + 1e-7)


def test_candidate_screen_against_full_reanalysis(lab):
    from benchmarks.wavelet.mark import trial

    result = trial(lab.Case(elements=4))
    assert len(result["trials"]) == 5
    for row in result["trials"]:
        assert row["load"] > 0 and row["score"] > 0
        assert len(row["phases"]) == 4
        assert max(p["relative_error"] for p in row["phases"]) < 1e-6
        zero = row["phases"][0]
        assert zero["predicted"] == pytest.approx(zero["actual"], rel=1e-5, abs=1e-7)


def test_continuous_reservation_preserves_first_twenty_inputs(lab):
    import json

    from benchmarks.wavelet.reserved import manifest

    root = Path(lab.__file__).parent / "results" / "common"
    old = (root / "reserved.jsonl").read_text().splitlines()
    current = (root / "continuous.jsonl").read_text().splitlines()
    assert current[:20] == old[:20]
    rows = list(manifest())
    assert len(rows) == 30
    assert rows == [json.loads(line) for line in current]
    assert [r["name"] for r in rows[20:]] == [f"continuous-{i:02d}" for i in range(1, 11)]


def test_split_derivative_metric_preserves_loaded_and_constrained_columns(lab):
    from benchmarks.wavelet.rechecks import NARROW

    bar = lab.Barrel(NARROW)
    space = lab.Space("split", degrees=(6, 14))
    a = lab.solve(bar, space)
    b = lab.solve(bar, space, jets=True)
    theta, _ = lab.quadrature(lab.CHECK, bar.edge, extra=5)
    for f, g in zip(a.families, b.families, strict=True):
        change = np.linalg.solve(f.change, g.change)
        np.testing.assert_allclose(f.at(theta) @ change, g.at(theta), rtol=1e-8, atol=1e-8)
        np.testing.assert_allclose(change[-2:, :-2], 0, atol=1e-14)
        if f.k == 0:
            np.testing.assert_allclose(change[:, 0], np.eye(len(change))[:, 0], atol=1e-13)
    np.testing.assert_allclose(a.loads, b.loads, rtol=1e-6)
    assert b.metrics["reaction_kip"] == pytest.approx(1000.0, abs=1e-6)
    assert b.metrics["section_kip"] == pytest.approx(-1000.0, abs=0.001)
    assert b.metrics["pickup"] == pytest.approx(a.metrics["pickup"], rel=1e-8)
    with pytest.raises(ValueError, match="split reference"):
        lab.solve(bar, lab.EDGE, jets=True)
