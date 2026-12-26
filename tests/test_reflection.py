"""A mirror through the strip pairs real modes in the conjugate phases."""

from dataclasses import replace
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")

from scipy.linalg import eigh

from tensyl.shells.analysis import prestress
from tensyl.shells.system import families, reflection


@pytest.fixture(scope="module")
def study():
    with pytest.MonkeyPatch.context() as paths:
        paths.syspath_prepend(str(Path(__file__).parents[1]))
        yield import_module("benchmarks.wavelet.integration")


def dense(band):
    rows, cols = np.indices((band.shape[1],) * 2)
    distance = abs(rows - cols)
    return np.where(
        distance < len(band), band[np.minimum(distance, len(band) - 1), np.minimum(rows, cols)], 0
    )


@pytest.mark.parametrize("count, phase", [(3, 1), (6, 1), (6, 2)])
def test_both_real_modes_have_the_same_work(study, count, phase):
    base = study.drawing(study.Case(elements=2), count=count, angle=0.217)
    model = base.fourier(range(0, 13, count), enrichment=study.Fit(reflect=True))
    state = model.solve(study.INCREMENT, geometry="linear")
    zero, full, groups, axis = prestress._spaces(state, tuple(range(13)), None)
    space = zero.space.extend(
        (0, *groups[phase]), zero.angles * count, 1, cutoff=full.cutoff, phase=phase
    )
    g, k, _, pair = prestress._bands(state, zero, space, axis)
    G, K, _, _ = prestress._bands(state, zero, space, None)
    assert k.shape[1] * 2 == K.shape[1]
    v = np.random.default_rng(211).normal(size=k.shape[1])
    for small, original in ((g, G), (k, K)):
        # Include every row in the omitted parity in this comparison.
        expected = dense(original) @ pair.expand(v)
        actual = pair.expand(dense(small) @ v)
        assert np.linalg.norm(actual - expected) < 1e-7 * np.linalg.norm(expected)
    a = eigh(dense(g), dense(k), eigvals_only=True, subset_by_index=(0, 3))
    b = eigh(dense(G), dense(K), eigvals_only=True, subset_by_index=(0, 7))
    np.testing.assert_allclose(b, np.repeat(a, 2), rtol=1e-7)


def test_reflection_is_conditional(study):
    base = study.drawing(study.Case(elements=4))
    fit = study.Fit(reflect=True)
    model = base.fourier((0, 6), enrichment=fit)
    assert reflection.axis(model, study.INCREMENT) == 0
    assert reflection.axis(model, replace(study.INCREMENT, pressure=100)) is None
    assert reflection.axis(model, study.INCREMENT, loads=(object(),)) is None
    assert reflection.axis(base.fourier((0, 6), enrichment=study.Fit()), study.INCREMENT) is None
    one_side = replace(fit, details=(("wall/land:0:left", 0, 0),))
    assert reflection.axis(base.fourier((0, 6), enrichment=one_side), study.INCREMENT) is None
    abd = np.eye(6)
    abd[2, 1] = abd[1, 2] = 1e-4
    assert not reflection._symmetric(abd)
    state = model.solve(study.INCREMENT, geometry="linear")
    zero, *_ = prestress._spaces(state, tuple(range(7)), None)
    zero.local = zero.local.copy()
    zero.local.reshape(-1, zero.space.width)[4, 0] += 1
    with pytest.raises(ArithmeticError, match="preload"):
        reflection.check_preload(zero, 0)


def test_limit_includes_unpaired_phases(study):
    orders = tuple(range(37))
    for n in (384, 768):
        base = study.drawing(study.Case(elements=n))
        model = base.fourier(range(0, 37, 6), enrichment=study.Fit(reflect=True))
        groups = families.split(orders, 6)
        assert families.direct_bytes(model, groups) > families.DIRECT_LIMIT
        paired = families.direct_bytes(model, groups, paired=True)
        assert paired == families.direct_bytes(model, {0: groups[0]})
        assert (paired <= families.DIRECT_LIMIT) == (n == 384)


@pytest.mark.parametrize("dimensions, phase", [((2.5, 0.275, 0.25), 1), ((0.75, 0.36, 0.2), 2)])
def test_paired_winner_reconstructs_full_circle(study, dimensions, phase):
    case = study.Case("inward", 1, *dimensions)
    _, mode, _ = study.run(case, study.Fit(reflect=True))
    _, original, _ = study.run(case)
    assert min(mode.families, key=lambda f: f.value).phase == phase
    for a, b in zip(mode.families, original.families, strict=True):
        assert a.paired == (a.phase in (1, 2))
        assert a.coordinates * (1 + a.paired) == b.coordinates
        assert a.value == pytest.approx(b.value, rel=1e-7)
    assert study.match(mode, study.solve(study.Barrel(case), study.CHECK)) >= 0.99
