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
