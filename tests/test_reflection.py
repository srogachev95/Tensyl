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


@pytest.mark.parametrize(
    "degree,angle,altered", [(3, 0.0, False), (4, 0.217, False), (3, 0.217, True)]
)
def test_both_parities_against_the_entire_pencil(study, degree, angle, altered):
    from benchmarks.wavelet.circle import WIDTHS, cylinder

    from tensyl.shells.system import action

    base = study.drawing(study.Case(elements=2, width=0.75), count=1, angle=angle)
    if altered:
        base = cylinder(study.Case(elements=2), WIDTHS["altered"], angle)
    orders = tuple(range(7))
    fit = study.Fit(stock=degree, panel=3, reach=0, reflect=True)
    model = base.fourier(orders, enrichment=fit)
    state = model.solve(study.INCREMENT, geometry="linear")
    zero, _, _, axis = prestress._spaces(state, orders, None)
    expected = angle + (2 * np.pi / 3 if altered else 0)
    assert np.sin(axis - expected) == pytest.approx(0, abs=1e-14)
    G, K, _, _ = prestress._bands(state, zero, zero.space, None)
    full = [dense(G), dense(K)]
    cache = action.prepare(zero._projection, zero.local, zero.args, 0.0, 1, geometric=True)
    blocks = reflection.halves(
        zero.space,
        axis,
        zero.metric.free,
        terms=tuple(reflection.folded(zero._projection, cache, axis)),
    )
    assert blocks[0].terms[0][1].shape[1] < len(zero.space.theta)
    assert sum(np.count_nonzero(p.retained) for p in blocks) == len(full[0])
    minima = []
    for block in blocks:
        g, k, _, _ = prestress._bands(state, zero, zero.space, axis, pair=block)
        x = np.random.default_rng(73).normal(size=g.shape[1])
        for small, original in zip((g, k), full, strict=True):
            actual = block.expand(dense(small) @ x)
            expected = original @ block.expand(x)
            assert np.linalg.norm(actual - expected) < 1e-7 * np.linalg.norm(expected)
        minima.append(eigh(dense(g), dense(k), eigvals_only=True, subset_by_index=(0, 0))[0])
    mode = state.linear_buckling(orders=orders)
    assert len(mode.families) == 1
    assert mode.families[0].coordinates == len(full[0])
    # Three factors for the first search, then at least the unloaded
    # and shifted factors in the second parity. Search it if it governs.
    assert mode.families[0].factorizations >= (8 if minima[1] < minima[0] else 5)
    assert mode.factor_interval is not None
    assert mode.factor_interval[0] < -1 / min(minima)
    assert mode.factor == pytest.approx(-1 / min(minima), rel=1e-7)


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


def test_one_changed_strip_must_have_a_matching_opposite_side(study):
    from benchmarks.wavelet.circle import WIDTHS, cylinder

    fit = study.Fit(stock=3, panel=3, reach=0, reflect=True)
    case = study.Case(elements=2)
    widths = WIDTHS["altered"]
    base = cylinder(case, widths, 0.0)
    assert reflection.axis(base.fourier(range(7), enrichment=fit), study.INCREMENT) is not None
    uneven = cylinder(case, (0.751, *widths[1:]), 0.0)
    assert reflection.axis(uneven.fourier(range(7), enrichment=fit), study.INCREMENT) is None
    detailed = replace(fit, details=(("wall/strip1:0:stock", 0, 0),))
    assert reflection.axis(base.fourier(range(7), enrichment=detailed), study.INCREMENT) is None


def test_ambiguous_second_parity_runs_the_whole_search(study, monkeypatch):
    model = study.drawing(study.Case(elements=4, width=0.75), count=1).fourier(
        range(9), enrichment=study.Fit(stock=3, panel=3, reach=0, reflect=True)
    )
    state = model.solve(study.INCREMENT, geometry="linear")
    normal = state.linear_buckling(orders=range(9))
    monkeypatch.setattr(prestress, "lower_factor", lambda *args: None)
    repeated = state.linear_buckling(orders=range(9))
    assert repeated.families[0].factorizations >= 8
    assert normal.factor and repeated.factor == pytest.approx(normal.factor, rel=1e-8)


@pytest.mark.parametrize("count, angle", [(2, 0.217), (3, 0.217), (6, 0.0), (6, 0.217)])
def test_same_folded_work_for_all_sector_phases(study, count, angle, monkeypatch):
    from tensyl.shells.system import action

    base = study.drawing(study.Case("outward", elements=2), count=count, angle=angle)
    model = base.fourier(tuple(range(0, 13, count)), enrichment=study.Fit(reflect=True))
    state = model.solve(study.INCREMENT, geometry="linear")
    orders = tuple(range(13))
    zero, full, groups, axis = prestress._spaces(state, orders, None)
    cache = action.prepare(zero._projection, zero.local, zero.args, 0.0, 1, geometric=True)
    terms = tuple(reflection.folded(zero._projection, cache, axis))
    assert terms[0][1].shape[1] < len(zero.space.theta)
    for phase in range(count // 2 + 1):
        space = zero.space
        if phase:
            space = space.extend(
                (0, *groups[phase]), zero.angles * count, 1, cutoff=full.cutoff, phase=phase
            )
        G, K, _, _ = prestress._bands(state, zero, space, None)
        fixed, ties = families.constraints(base, state.case, space, omit_constant=bool(phase))
        free = np.ones((base._mesh.size, space.width), dtype=bool)
        free.flat[fixed] = False
        if not phase or 2 * phase == count:
            blocks = reflection.halves(space, axis, free, terms=terms)
            assert sum(p.retained.sum() for p in blocks) == K.shape[1]
        else:
            pair = reflection.pair(space, axis, base._mesh.size, fixed, ties)
            pair.terms = terms
            blocks = [pair]
        for block in blocks:
            g, k, _, _ = prestress._bands(state, zero, space, None, pair=block)
            x = np.random.default_rng(73).normal(size=g.shape[1])
            for small, original in ((g, G), (k, K)):
                actual = block.expand(dense(small) @ x)
                expected = dense(original) @ block.expand(x)
                assert np.linalg.norm(actual - expected) < 1e-7 * np.linalg.norm(expected)
    cached = state.linear_buckling(orders=orders)
    monkeypatch.setattr(action, "_MAX_BYTES", 0)
    streamed = state.linear_buckling(orders=orders)
    assert cached.factor_interval and streamed.factor_interval
    for a, b in zip(cached.families, streamed.families, strict=True):
        assert a.value == pytest.approx(b.value, rel=1e-7)
