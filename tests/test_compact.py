"""Independent child polynomials check both derivatives and virtual work."""

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")

from scipy.special import roots_legendre

from tensyl.shells.element.mesh import hermite_basis
from tensyl.shells.system.compact import Interval, detail, parent


@pytest.mark.parametrize("p", [3, 4, 6, 7, 12, 20])
def test_two_scale_identity(p):
    x, w = roots_legendre(p + 5)
    t = np.r_[x + 1, x + 3] / 4
    weights = np.tile(w / 4, 2)
    a = detail(t, p)
    assert a.shape == (len(t), 3, p - 1)
    np.testing.assert_allclose(detail([0, 1], p)[:, :2], 0, atol=3e-15)
    z = np.column_stack([parent(t, p)[:, 2], a[:, 2]])
    np.testing.assert_allclose(z.T @ (weights[:, None] * z), np.eye(2 * p - 4), atol=2e-13)
    # Build the child field from one cubic Hermite pair and two sets
    # of clamped powers. Check the full map, including a distributed load.
    y = (x + 1) / 2
    jet = np.stack(hermite_basis(y, 0.0), axis=1)
    pair = np.concatenate([jet[:, :, 2:], jet[:, :, :2]])
    child = np.zeros((len(t), 3, len(z.T)))
    child[:, :, :2] = pair
    for j in range(p - 3):
        c = np.polynomial.Legendre.basis(j, domain=[0, 1])
        b = c * np.polynomial.Polynomial([0, 0, 1, -2, 1]).convert(
            kind=np.polynomial.Legendre, domain=[0, 1]
        )
        values = np.stack([b.deriv(i)(y) for i in range(3)], axis=1)
        child[: len(y), :, 2 + j] = values
        child[len(y) :, :, p - 1 + j] = values
    child *= np.array([1, 2, 4])[None, :, None]
    full = np.concatenate([parent(t, p), a], axis=2)
    transfer = z.T @ (weights[:, None] * child[:, 2])
    np.testing.assert_allclose(full @ transfer, child, atol=1e-10)
    np.testing.assert_allclose(
        (weights * np.exp(t)) @ full[:, 0] @ transfer,
        (weights * np.exp(t)) @ child[:, 0],
        atol=2e-12,
    )


def test_detail_tree_support_and_bond():
    with pytest.raises(ValueError, match="parent"):
        Interval("land", -0.1, 0.2, 6, ((1, 1),))
    patch = Interval("land", -0.1, 0.2, 6, ((0, 0), (1, 1)), True)
    x = np.array([-0.08, -0.03, 0.011, 0.087, 0.14])
    a, b = patch.at(x, 1)
    assert a.shape[-1] == 13
    np.testing.assert_array_equal(a[:2, :, -5:], 0)
    np.testing.assert_array_equal(a[-1], 0)
    np.testing.assert_allclose(patch.at(x + 1, 1)[0], a, atol=1e-10)
    for i, jet in enumerate((a, b)):
        diff = (patch.at(x + 1e-7, 1)[i] - patch.at(x - 1e-7, 1)[i]) / 2e-7
        np.testing.assert_allclose(diff[:, :2], jet[:, 1:], rtol=1e-7, atol=2e-7)
    _, interior = patch.at(0.1, 1, side="left")
    _, exterior = patch.at(0.1, 1)
    np.testing.assert_array_equal(interior[0], exterior[0])
    np.testing.assert_allclose(interior[1] - exterior[1], [0, 1])


@pytest.fixture(scope="module")
def study():
    from importlib import import_module
    from pathlib import Path

    with pytest.MonkeyPatch.context() as paths:
        paths.syspath_prepend(str(Path(__file__).parents[1]))
        yield import_module("benchmarks.wavelet.integration")


@pytest.mark.parametrize("k", range(4))
def test_phase_traces_replay_and_virtual_work(study, k):
    import json

    from tensyl.shells.solve.metric import Metric
    from tensyl.shells.system.angular import Angular
    from tensyl.shells.system.families import constraints, split

    case = study.Case(elements=4)
    base = study.drawing(case, angle=-0.009)
    patch = "wall/land:0:stock"
    fit = study.Fit(details=((patch, 0, 0), (patch, 1, 1)))
    coarse = base.fourier((0, 6), enrichment=fit)
    orders = split(range(13), 6)[k]
    orders = (0, *orders) if k else orders
    space = coarse.space.extend(orders, 126 if k else 21, 1 if k else 6, phase=k)
    again = Angular.from_record(json.loads(json.dumps(space.record())))
    t = np.linspace(-0.33, 2.7, 45)
    np.testing.assert_array_equal(space.at(t), again.at(t))
    with pytest.raises(ValueError, match="version"):
        Angular.from_record(dict(space.record(), version=3))
    fixed, _ = constraints(base, study.INCREMENT, space, omit_constant=bool(k))
    metric = Metric(base, study.INCREMENT, orders, space=space, omit_constant=bool(k))
    np.testing.assert_array_equal(np.flatnonzero(~metric.free), fixed)
    # Each edge admits a separate slope jump for each independent phase.
    breaks = np.asarray(space.knots)
    left, right = space.at(breaks, side="left"), space.at(breaks)
    np.testing.assert_allclose(left[:, 0], right[:, 0], atol=2e-9)
    jump = left[:, 1] - right[:, 1]
    assert space.released == (4 if k in (1, 2) else 2)
    for j in range(6):
        rank = np.linalg.matrix_rank(jump[:, metric.free[6 + j]], tol=1e-6)
        assert rank == (0 if j in (2, 3) else space.released)
    rng = np.random.default_rng(319)
    q = rng.normal(size=metric.size)
    f = rng.normal(size=metric.raw)
    assert q @ metric.adjoint(f) == pytest.approx(np.sum(f * metric.expand(q)), rel=1e-10)
    full = coarse.space.extend(tuple(range(13)), 126, 1)
    old = metric.expand(q)
    new = full.transfer(space, old)
    np.testing.assert_array_equal(new[2::6, -full.released :], 0)
    np.testing.assert_array_equal(new[3::6, -full.released :], 0)
    np.testing.assert_allclose(full.at(t) @ new.T, space.at(t) @ old.T, rtol=2e-6, atol=2e-8)


def test_nested_transfer_load_and_cache_key(study):
    from tensyl.shells.system.angular import AngularCache

    base = study.drawing(study.Case(elements=4))
    fit = study.Fit(details=(("wall/land:0:right", 0, 0),))
    with AngularCache().activate():
        old = base.fourier((0, 6), enrichment=study.Fit())
        fine = base.fourier((0, 6), enrichment=fit)
        assert fine.space is not old.space
        assert fine.space is base.fourier((0, 6), enrichment=fit).space
    assert fine.width == old.width + 6
    with pytest.raises(ValueError, match="linear geometry"):
        fine.solve(study.INCREMENT)
    with pytest.raises(ValueError, match="linear geometry"):
        fine.trace(study.INCREMENT)
    with pytest.raises(ValueError, match="linear geometry"):
        fine.buckling(study.INCREMENT)
    with pytest.raises(ValueError, match="Unknown"):
        base.fourier((0, 6), enrichment=study.Fit(details=(("unknown", 0, 0),)))
    q = np.random.default_rng(124).normal(size=old.width)
    x = np.linspace(0.001, np.pi, 141)
    v = fine.space.transfer(old.space, q)
    np.testing.assert_allclose(fine.space.at(x) @ v, old.space.at(x) @ q, atol=3e-7, rtol=1e-7)
    strip = next(iter(base.assembly.region_map.values()))
    load = fine.space.load(strip, 107.95, "total")
    assert load[0] == pytest.approx(1 / (2 * np.pi))
    assert v @ load == pytest.approx(q @ old.space.load(strip, 107.95, "total"), rel=1e-9)
    state = fine.solve(study.INCREMENT, geometry="linear")
    mode = state.linear_buckling(orders=range(7))
    assert mode.factor and mode.bound and mode.resolution()[0].half_wave
    assert state.linear_buckling(orders=range(13)).factor is None


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_common_cylinder_against_fitted_sector(study, side):
    case = study.Case(side=side)
    state, mode, data = study.run(case)
    trial = study.solve(study.Barrel(case), study.fitted(36)[1])
    assert mode.factor and mode.bound and mode.bound < -mode.reciprocal
    assert study.match(mode, trial) > 0.999999
    for key in ("kip", "shortening", "pickup"):
        assert data[key] == pytest.approx(trial.metrics[key], rel=2e-8)
    assert data["axial_kip"] == -1000
    assert data["pressure"] == 0
    assert data["start_kip"] == pytest.approx(1000, rel=1e-10)
    assert data["support_kip"] == pytest.approx(0, abs=1e-7)
    assert abs(data["hoop_jump"]) < 0.002
    assert abs(data["moment_jump"]) < 0.001
    np.testing.assert_allclose(
        state.pickup("wall", u=0.5, quadrature=100)["pickup"][0], data["pickup"], rtol=2e-10
    )


@pytest.mark.parametrize("order", [96, 144, 192])
def test_high_order_keeps_independent_jets(study, order):
    base = study.drawing(study.Case(elements=4))
    orders = range(0, order + 1, 6)
    space = base.fourier(orders, enrichment=study.Fit()).space
    other = base.fourier(orders, enrichment=study.Fit(), angles=5 * order).space
    assert len(other.theta) > len(space.theta)
    for s in (space, other):
        assert s.width == 2 * len(orders) - 1 + 17
        np.testing.assert_allclose(s.project.T @ s.phi[:, 0], np.eye(s.width), atol=2e-7)


def test_two_sided_check_and_finite_budget(study):
    from dataclasses import replace
    from functools import partial

    from tensyl import Accuracy, Probe
    from tensyl.shells.analysis.linear_check import check, guard

    base = study.drawing(study.Case(elements=4))
    fit = study.Fit(stock=4, panel=4)
    run = partial(
        check,
        base,
        study.INCREMENT,
        accuracy=Accuracy(max_order=18, guard=1),
        start=6,
        fit=fit,
        max_splits=2,
        probes={"load": Probe("wall", "N11", u=0.5)},
    )
    stopped = run(max_solves=2)
    assert stopped.reason == "solve_limit"
    assert stopped.factor is None and stopped.next_mesh == (4, 18)
    assert stopped.history[1]["values"]["load"] < 0
    assert len(stopped.history[1]["families"]) == 4
    assert "angular" in stopped.history[1] and "meridian" not in stopped.history[1]
    limited = run(max_solves=9, band_limit=1)
    assert limited.factor is None and limited.next_mesh == (4, 6)
    assert not limited.history and "bytes" in limited.reason

    state = base.fourier((0, 6), enrichment=fit).solve(study.INCREMENT, geometry="linear")
    mode = state.linear_buckling(orders=range(7))
    value = mode.factor
    assert value is not None
    assert guard(value, mode, 6, 0.001)["passed"]
    assert not guard(value * 1.1, mode, 6, 0.001)["lower_pass"]
    assert not guard(value * 0.9, mode, 6, 0.001)["upper_pass"]
    for bad in (
        replace(mode, families=mode.families[:-1]),
        replace(mode, bound=None),
        replace(mode, equilibrium_residual=1.0),
        replace(mode, sign_resolved=False),
    ):
        assert not guard(value, bad, 6, 0.001)["passed"]


@pytest.mark.parametrize("altered", [False, True])
def test_asymmetric_land_rotation_and_normal_constraint(study, altered):
    from dataclasses import replace

    def prepare(angle):
        base = study.drawing(study.Case(elements=2, width=0.75), count=1, angle=angle)
        if altered:
            strip = next(iter(base.assembly.region_map.values()))
            lands = tuple(
                replace(
                    strip,
                    angle=angle + j * np.pi / 3,
                    width=1.25 if j == 2 else 0.75,
                    name=f"strip{j}",
                )
                for j in range(6)
            )
            base = base.with_regions({"wall": lands})
        return base.fourier(range(7), enrichment=study.Fit(stock=4, panel=4))

    a, b = prepare(0), prepare(0.219)
    assert a.repeats == b.repeats == 1
    assert a.space.released == (12 if altered else 2)
    state = a.solve(study.INCREMENT, geometry="linear")
    rotated = b.solve(study.INCREMENT, geometry="linear")
    angles = np.linspace(-0.3, 6.0, 81)
    x = state.q.reshape(-1, a.width)
    y = rotated.q.reshape(-1, b.width)
    np.testing.assert_array_equal(x[2::6, -a.space.released :], 0)
    np.testing.assert_array_equal(x[3::6, -a.space.released :], 0)
    np.testing.assert_allclose(
        a.space.at(angles) @ x.T, b.space.at(angles + 0.219) @ y.T, rtol=1e-6, atol=2e-8
    )
    first = state.linear_buckling(orders=range(7))
    other = rotated.linear_buckling(orders=range(7))
    assert first.factor and other.factor == pytest.approx(first.factor, rel=2e-8)


def test_cylinder_derivation_against_shell_variations(study):
    from benchmarks.wavelet.cylinder import Cylinder

    case = study.Case("outward", 2, 8.0, 0.18, 1.0, elements=4)
    local, shell = Cylinder(case), study.Barrel(case)
    np.testing.assert_allclose(local.Bmid, shell.Bmid, atol=2e-14)

    # Compare the work of all six stress components. The two axial rules
    # use different points, so integrate with a linear stress gradient first.
    def integrated(model):
        z, _ = np.polynomial.legendre.leggauss(len(model.B))
        return np.einsum("i,ijkl->jkl", 1 + z, model.initial.reshape(len(z), 6, 36, 36))

    for a, b in [(local.elastic, shell.elastic), (integrated(local), integrated(shell))]:
        for actual, expected in zip(a, b, strict=True):
            assert np.linalg.norm(actual - expected) < 1e-12 * np.linalg.norm(expected)


def test_wide_cylinder_storage_counts_only_admissible_slots(study):
    from dataclasses import replace

    from tensyl.shells.system import families

    groups = families.split(range(37), 6)
    for elements in (192, 384):
        base = study.drawing(replace(study.WIDE, elements=elements))
        model = base.fourier(range(0, 37, 6), enrichment=study.Fit())
        # Phase 1 has 59 columns. Suppress the constant in all six
        # slots and four in-plane releases in both normal slots.
        free = 6 * 58 - 2 * 4
        estimate = families.direct_bytes(model, groups)
        assert estimate == 3 * 8 * (elements + 1) * free * 2 * free
        assert (estimate <= families.DIRECT_LIMIT) == (elements == 192)


def test_sharp_strip_work_and_two_sided_resultants_rotate_together(study):
    from benchmarks.wavelet.bond import fixture, readings

    def trial(angle):
        model, radius, edges = fixture(angle, 12, study.COARSE)
        return list(readings(model, radius, edges, angle))

    a, b = trial(0), trial(0.217)
    assert [r["load"] for r in a] == ["tension", "torsion", "bending"]
    for first, rotated in zip(a, b, strict=True):
        for row in (first, rotated):
            assert row["reaction"] == pytest.approx(-row["applied"], rel=1e-9)
        for region in ("land", "acreage"):
            np.testing.assert_allclose(first[region], rotated[region], atol=1e-6, rtol=1e-7)
    assert a[0]["land"][1][0] > a[0]["acreage"][1][0] > 0
    assert a[1]["land"][1][2] < 0


@pytest.mark.parametrize("n", [1, 16, 96, 192])
def test_bernoulli_tail_reconstructs_the_edge_jets(n):
    from tensyl.shells.system.angular import jets

    period = np.pi / 3
    q = np.arange(1, n + 1)
    points = np.r_[
        0.0, 1e-9, 0.59 / (n + 1), 0.61 / (n + 1), np.linspace(0.001, 0.999, 80), 1 - 1.0e-9
    ]
    for side in ("left", "right"):
        direct = jets(points * period, [0.0], period, side=side)
        tail = jets(points * period, [0.0], period, side=side, tail=n)
        phase = np.exp(2j * np.pi * points[:, None] * q)
        for j in range(3):
            for i, p in enumerate((3, 4)):
                low = -2 * np.real(phase @ ((2j * np.pi * q) ** (j - p))) / period**j
                np.testing.assert_allclose(
                    tail[:, j, i] + low, direct[:, j, i], rtol=1e-12, atol=2e-13
                )


@pytest.mark.parametrize("phase", [1, 2, 3])
def test_high_order_phase_jets_on_a_second_rule(study, phase):
    from tensyl.shells.system.angular import Angular
    from tensyl.shells.system.families import split

    n = 192
    base = study.drawing(study.Case(elements=4))
    zero = base.fourier(range(0, n + 1, 6), enrichment=study.Fit()).space
    orders = (0, *split(range(n + 1), 6)[phase])
    space = zero.extend(orders, zero.minimum * 6, 1, cutoff=n, phase=phase)
    assert space.tail == n
    wider = zero.extend(orders, 30 * n, 1, cutoff=n, phase=phase)
    a = space.at(wider.theta)[:, 0]
    gram = a.T @ (wider.weights[:, None] * a)
    np.testing.assert_allclose(gram, np.diag([1] + [0.5] * (space.width - 1)), atol=1e-7)
    t = np.linspace(-0.525, 0.515, 73)
    saved = Angular.from_record(space.record())
    np.testing.assert_array_equal(saved.at(t), space.at(t))
    np.testing.assert_allclose(space.at(t), space.at(t + 2 * np.pi), rtol=1e-7, atol=1e-6)


def test_high_order_remainder_respects_sparse_retained_orders():
    from tensyl.shells.system.edge_tail import removed

    assert removed((0, 6, 12, 24, 96), 6, 0, 1, 96) == 2
    assert removed((0, 1, 5, 11, 95), 1, 1, 6, 96) == 6


@pytest.mark.parametrize("count", [1, 2, 3, 6])
def test_separated_initial_and_elastic_work_on_each_strip(study, count):
    from tensyl.shells.element import harmonics
    from tensyl.shells.system import action

    base = study.drawing(study.Case(elements=4), count=count, angle=0.217)
    model = base.fourier((0, count, 2 * count), enrichment=study.Fit())
    ref = base._args(study.INCREMENT, 0.0)
    projection = model._projection
    rng = np.random.default_rng(533)
    local = rng.normal(scale=1e-4, size=(4, 12 * model.width))
    _, elastic = projection.derivatives(np.zeros_like(local), ref, 0.0)
    actual = action.linear_elements(projection, ref)
    assert np.linalg.norm(actual - elastic) <= 1e-12 * np.linalg.norm(elastic)
    trial = action.linear_product(projection, ref, local)
    pointwise = projection.product(np.zeros_like(local), local, ref, 0.0)
    assert np.linalg.norm(trial - pointwise) <= 2e-11 * np.linalg.norm(pointwise)
    for args in [(*projection.args(ref), projection.phi), projection.strips[0].args(0.0)]:
        # Include a nonzero thermal offset in all six resultant slots.
        thermal = rng.normal(scale=500.0, size=(len(local), 6))
        args = (*args[:4], thermal, *args[5:])
        frozen = action._frozen(local, *args)
        expected = harmonics.meridian_blocks(*frozen)
        blocks = action._term(local, args, 1, geometric=True).H
        assert np.linalg.norm(blocks - expected) <= 1e-12 * np.linalg.norm(expected)
        v = rng.normal(size=local.shape)
        point = harmonics.product(frozen[0], v, *frozen[1:])
        product = action._term(local, args, 1, geometric=True).product(v)
        assert np.linalg.norm(product - point) <= 1e-11 * np.linalg.norm(point)


def test_replay_and_restart_retest_every_saved_window(study):
    import json
    from dataclasses import replace

    from tensyl import Accuracy, Probe
    from tensyl.shells.analysis.linear_check import check, replay

    base = study.drawing(study.Case(elements=2))
    case = study.INCREMENT
    probes = {"land": Probe("wall", "N11", u=0.5, theta=0.0, region="land")}
    fit = study.Fit(stock=4, panel=4, reflect=True, details=(("wall/land:0:stock", 0, 0),))
    loose = Accuracy(max_order=18, guard=1, stability=0.5, output=0.5)
    opts = dict(start=6, max_splits=2, max_solves=4)
    a = check(base, case, fit=fit, probes=probes, accuracy=loose, **opts)
    assert a.reason == "solve_limit"
    row = json.loads(json.dumps(a.history[-1]))
    mode, repeated = replay(base, case, row, probes=probes)
    assert mode.factor == pytest.approx(row["factor"], rel=1e-10)
    assert repeated["values"] == pytest.approx(row["values"])
    with pytest.raises(ValueError, match="original meridian"):
        replay(base.refine(), case, row)
    # Changing the reported history must not seed the next solve.
    a.history[0]["factor"] = -1.0
    strict = replace(loose, stability=1e-9)
    opts.update(max_solves=5)
    b = a.restart(accuracy=strict, **opts)
    c = check(base, case, fit=fit, probes=probes, accuracy=strict, **opts)
    assert b.factor is None and b.next_mesh == c.next_mesh
    assert [r["reused"] for r in b.history] == [True] * 4 + [False]
    for x, y in zip(b.history, c.history, strict=True):
        assert x["factor"] == pytest.approx(y["factor"], rel=1e-10)
        for key in ("angular", "meridian"):
            if key in y:
                assert x[key]["passed"] == y[key]["passed"]
    assert not b.history[1]["angular"]["passed"]
    stopped = b.restart(accuracy=strict, **dict(opts, max_solves=1))
    assert len(stopped.history) == 1 and stopped.factor is None
    limited = b.restart(accuracy=strict, **opts, band_limit=1)
    assert limited.factor is None and not limited.history


@pytest.mark.parametrize("angle", [0.0, 0.217])
def test_touching_strips_own_one_relative_slope(study, angle):
    import json
    from dataclasses import replace

    from tensyl.shells.system.angular import Angular

    def strip(t):
        model = study.drawing(study.Case(elements=4, thickness=t))
        return next(iter(model.assembly.region_map.values()))

    base = study.drawing(study.Case(elements=4))
    a, b = strip(0.325), strip(0.275)
    radius = base._mesh.reference[0, 0, 0]
    a = replace(a, name="a", angle=angle - a.width / (2 * radius))
    b = replace(b, name="b", angle=angle + b.width / (2 * radius))
    model = base.with_regions({"wall": (b, a)}).fourier((0, 6, 12), enrichment=study.Fit())
    s = model.space
    assert s.released == len(s.knots) == 3
    assert len(s.owners) == 4
    assert len(s.intervals) == 4
    saved = Angular.from_record(json.loads(json.dumps(s.record())))
    np.testing.assert_array_equal(s.phi, saved.phi)
    xyz = np.array(s.knots)
    left, right = s.at(xyz, side="left"), s.at(xyz)
    np.testing.assert_allclose(left[:, 0], right[:, 0], atol=2e-7)
    assert np.linalg.matrix_rank(left[:, 1] - right[:, 1], tol=1e-5) == 3
    fine = model.base.fourier(
        (0, 6, 12, 18), enrichment=study.Fit(details=(("wall/b:0:stock", 0, 0),))
    ).space
    q = np.random.default_rng(117).normal(size=saved.width)
    v = fine.transfer(saved, q)
    for side in ("left", "right"):
        np.testing.assert_allclose(
            fine.at(xyz, side=side) @ v, saved.at(xyz, side=side) @ q, rtol=2e-6, atol=2e-7
        )
    state = model.solve(study.INCREMENT, geometry="linear")

    def point(name, shift=0):
        return state.at("wall", u=0.5, theta=angle + shift, region=name)

    for name, sign in (("a", -1), ("b", 1)):
        np.testing.assert_allclose(
            point(name).membrane_force,
            point(name, sign * 1e-10).membrane_force,
            rtol=1e-6,
            atol=1e-4,
        )
    with pytest.raises(ValueError, match="two strips"):
        point("acreage")
    mode = state.linear_buckling(orders=range(13))
    assert mode.factor_interval is not None


@pytest.mark.parametrize("repeat", [1, 6])
def test_unloaded_metric_matches_pointwise_elastic_work(study, repeat):
    from tensyl.shells.element import harmonics
    from tensyl.shells.solve.metric import Metric

    base = study.drawing(study.Case(elements=4), count=repeat)
    model = base.fourier((0, repeat), enrichment=study.Fit())
    space = model.space
    metric = Metric(base, study.INCREMENT, space.orders, space=space)
    x = np.random.default_rng(319).normal(size=metric.size)
    q = metric.expand(x)
    # Include harmonics, every detail and both constrained slope traces.
    local = q[base._mesh.indices].reshape(4, -1)
    _, K = harmonics.derivatives(
        np.zeros_like(local), *space.args(base._args(study.INCREMENT, 0.0)), phi=space.phi
    )
    work = np.einsum("ei,eij,ej->", local, K, local)
    assert work == pytest.approx(x @ x, rel=2e-9)
    np.testing.assert_allclose(metric.reduce(q), x, atol=1e-9)


@pytest.mark.parametrize("radii", [(1.0, 2.0), (2.0, 1.0)])
def test_fixed_detail_integrates_physical_edge_derivatives(radii):
    from dataclasses import replace

    import tensyl as ts

    steel = ts.IsotropicMaterial(70e9, 0.26)
    panel = ts.Wall(ts.Sheet(0.01, steel))
    strip = ts.Land(wall=ts.Wall(ts.Sheet(0.014, steel)), width=0.2, count=6, angle=0.01)
    part = ts.Shell(surface=ts.ConicalFrustum(*radii, length=3.0), wall=panel, elements=4)
    base = ts.Assembly({"wall": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    from tensyl.shells.system.compact import Fit

    fit = Fit(stock=3, reach=0, sharp=False, details=(("wall/land:0:stock", 0, 0),))
    space = base.with_regions({"wall": (strip,)}).fourier((0, 6, 12), enrichment=fit).space
    # Move the material limits while holding the approximation fixed.
    # The derivative of a Gram matrix depends only on its two end traces.
    for r in base._mesh.reference[..., 0].ravel():
        endpoints = strip.angle + np.array([-0.5, 0.5]) * strip.width / r
        values = space.at(endpoints)[:, 0]
        left, right = values[:, :, None] * values[:, None, :] / space.period
        for key, expected in (("width", (left + right) / (2 * r)), ("angle", right - left)):
            h = 1.0e-6
            a = replace(strip, **{key: getattr(strip, key) + h})
            b = replace(strip, **{key: getattr(strip, key) - h})
            actual = (space.gram(a, r) - space.gram(b, r)) / (2 * h)
            assert np.linalg.norm(actual - expected) <= 2.0e-7 * np.linalg.norm(expected)


def test_rounded_nodal_and_bernoulli_records_span_the_same_motion(study):
    from tensyl.shells.system.angular import Angular

    base = study.drawing(study.Case(elements=4))
    fit = study.Fit(stock=3, reach=0, sharp=False, details=(("wall/land:0:stock", 0, 0),))
    new = base.fourier((0, 6, 12), enrichment=fit).space
    assert new.nodal
    saved = Angular.from_record(new.record())
    np.testing.assert_array_equal(saved.phi, new.phi)
    old = Angular.from_record(dict(new.record(), version=2))
    assert not old.nodal
    t = np.r_[np.linspace(-0.2, 1.1, 175), new.knots]
    x = np.random.default_rng(341).normal(size=old.width)
    for side in ("left", "right"):
        expected = old.at(t, side=side) @ x
        actual = new.at(t, side=side) @ new.transfer(old, x)
        for a, b in zip(actual.T, expected.T, strict=True):
            assert np.linalg.norm(a - b) < 1e-7 * np.linalg.norm(b)


def test_section_force_can_require_finer_elements_after_the_load_settles(study):
    from dataclasses import replace

    from tensyl import Accuracy
    from tensyl.shells.analysis.linear_check import check, replay

    base = study.drawing(study.Case(elements=4))
    # Isolate the force test from the change in the first eigenvalue.
    control = Accuracy(max_order=18, guard=1, stability=0.5, output=0.5, force=0.1)
    opts = dict(start=6, max_splits=2, max_solves=9)
    fit = study.Fit(reflect=True)
    result = check(base, study.INCREMENT, accuracy=control, fit=fit, section=("wall", 0.5), **opts)
    assert result.factor is not None
    strict = replace(control, force=1e-6)
    stopped = result.restart(accuracy=strict, **opts)
    assert all(r["reused"] for r in stopped.history)
    assert stopped.factor is None and stopped.reason == "refinement_limit"
    row = stopped.history[-1]
    assert row["meridian"]["upper_pass"] and row["meridian"]["lower_pass"]
    assert not row["meridian"]["section"]["force_pass"]
    assert row["section"]["force_error"] > strict.force
    assert row["section"]["total"] < 0 and row["section"]["start"] > 0
    _, repeated = replay(base, study.INCREMENT, row)
    assert repeated["section"]["total"] == pytest.approx(row["section"]["total"])
    final = stopped.restart(accuracy=strict, start=6, max_splits=4, max_solves=15)
    assert final.factor is not None
    assert final.history[-1]["elements"] == 64
    assert final.history[-1]["section"]["force_error"] <= strict.force
    with pytest.raises(ValueError, match="station"):
        check(base, study.INCREMENT, accuracy=control, fit=fit, section=("wall", 2), **opts)


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_nominal_sections_and_geometric_work(study, side):
    from importlib import import_module

    audit = import_module("benchmarks.wavelet.outward")
    case = study.Case(side, elements=4)
    cylinder = audit.Cylinder(case)
    np.testing.assert_allclose(audit.sections(side), cylinder.abd, atol=1e-9, rtol=1e-12)
    result = audit.compare(case)
    assert abs(sum(result["work_fraction"].values()) - 1) < 1e-8
    assert 0 < result["land_N11_fraction"] < 1
    for test in result["change"].values():
        assert test["kip"] <= test["fixed_kip"] * (1 + 1e-8)
        assert test["residual"] < 1e-7


def test_automatic_order_widens_on_the_same_three_meridians(study):
    from dataclasses import replace

    from tensyl import Accuracy
    from tensyl.shells.analysis.linear_check import check

    base = study.drawing(study.Case("outward", 3))
    control = Accuracy(max_order=36, guard=1, stability=0.001, force=1e-6)
    trial = check(
        base,
        study.INCREMENT,
        fit=study.Fit(reflect=True),
        accuracy=control,
        start=24,
        max_splits=4,
        max_solves=15,
        section=("wall", 0.5),
        auto_order=True,
    )
    assert trial.factor is None and trial.reason == "angular_limit"
    assert trial.next_mesh == (24, 42)
    assert len(trial.history) == 7 and trial.accepted is None
    assert [(r["elements"], r["order"]) for r in trial.history] == [
        (24, 36),
        (48, 36),
        (96, 36),
        (48, 24),
        (48, 30),
        (96, 24),
        (96, 30),
    ]
    assert not trial.history[-1]["angular"]["lower_pass"]
    assert trial.history[2]["meridian"]["passed"]
    settings = dict(accuracy=replace(control, max_order=48), start=24, max_splits=4)
    budget = trial.restart(**settings, max_solves=8)
    assert budget.reason == "solve_limit" and budget.next_mesh == (48, 42)
    assert budget.factor is None
    success = budget.restart(**settings, max_solves=10)
    assert success.reason == "compared"
    assert success.factor == pytest.approx(0.860372, abs=2e-6)
    assert [(r["elements"], r["order"]) for r in success.history[-3:]] == [
        (24, 42),
        (48, 42),
        (96, 42),
    ]
    assert sum(r["reused"] for r in success.history) == 8
    for r in success.history[-2:]:
        assert r["meridian"]["passed"] and r["angular"]["passed"]


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_bond_sensitivity_separates_preload_from_kinematics(study, side):
    from benchmarks.wavelet.continuity import compare

    row = compare(study.Case(side, elements=4), (4, 10))
    split = row["split"]
    joined = row["joined"]
    assert split["preload_dofs"] > joined["preload_dofs"]
    assert split["section_kip"] < 0 and joined["section_kip"] < 0
    assert row["joined_with_split_stress"]["kip"] >= split["kip"] * (1 - 1e-7)
    assert row["split_with_joined_stress"]["kip"] <= joined["kip"] * (1 + 1e-7)


def test_length_first_keeps_two_independent_angular_checks_per_final_mesh(study):
    from tensyl import Accuracy, Peak
    from tensyl.shells.analysis.linear_check import check, replay

    case = study.INCREMENT
    base = study.drawing(study.Case(elements=2))
    probes = {"land": Peak("wall", "N11", region="land", criterion="min")}
    control = Accuracy(max_order=18, guard=1, stability=0.5, output=0.5)
    opts = dict(start=6, max_splits=2)
    first = check(
        base,
        case,
        fit=study.Fit(reflect=True),
        probes=probes,
        auto_order=True,
        max_solves=6,
        accuracy=control,
        **opts,
    )
    assert first.factor is None and first.reason == "solve_limit"
    assert first.next_mesh == (8, 12)
    result = first.restart(accuracy=control, max_solves=7, **opts)
    assert result.reason == "compared"
    assert result.accepted is result.history[2]
    assert result.factor == result.accepted["factor"]
    assert result.accepted["order"] == 18 and result.accepted["elements"] == 8
    angular = [r for r in result.history if "angular" in r]
    assert {(r["elements"], r["order"]) for r in angular} == {
        (e, n) for e in (4, 8) for n in (12, 18)
    }
    assert all(r["angular"]["passed"] for r in angular)
    assert all("land" in r["peaks"] for r in result.history)
    mode, row = replay(base, case, result.accepted, probes=probes)
    assert mode.factor == pytest.approx(result.factor)
    assert row["peaks"] == result.accepted["peaks"]
    assert row["refined_peaks"] == result.accepted["refined_peaks"]
    assert result.accepted["angular"]["outputs"]["land"]["stations"]


def test_compare_competing_panel_peaks_at_the_same_stations(study):
    from tensyl import Accuracy, Peak
    from tensyl.shells.analysis.linear_check import check

    base = study.drawing(study.Case("inward"))
    result = check(
        base,
        study.INCREMENT,
        fit=study.Fit(reflect=True),
        start=24,
        max_splits=1,
        max_solves=2,
        auto_order=True,
        accuracy=Accuracy(max_order=36, guard=1, stability=0.001, output=0.005),
        probes={"panel": Peak("wall", "N11", region="acreage", criterion="min")},
    )
    coarse, fine = result.history
    reading = fine["meridian"]["outputs"]["panel"]
    assert reading["change"] < reading["tolerance"] < reading["cross_change"]
    assert reading["cross_change"] / reading["scale"] == pytest.approx(0.041295, abs=1e-5)
    assert reading["reason"] == "changing" and not reading["passed"]
    assert not fine["meridian"]["passed"] and result.factor is None
    assert 0 < coarse["peaks"]["panel"]["u"] < 1
    assert fine["peaks"]["panel"]["u"] in (0, 1)
    assert max(abs(r["before"] - r["after"]) for r in reading["stations"]) == pytest.approx(
        reading["cross_change"]
    )


def test_refine_reporting_grid_inside_a_narrow_strip(study):
    from tensyl import Peak

    base = study.drawing(study.Case(elements=2))
    state = base.fourier((0, 6), enrichment=study.Fit()).solve(study.INCREMENT, geometry="linear")
    peak = Peak("wall", "N11", samples_per_element=3, angles=16, criterion="min", region="land")
    normal = state.sample("wall", samples_per_element=3, angles=16, region="land")
    fine = state._sample("wall", 5, 16, "land", bisect=True)
    assert normal.u.shape == (2, 3, 5) and fine.u.shape == (2, 5, 9)
    np.testing.assert_allclose(fine.theta[:, ::2, ::2], normal.theta)
    value, where = peak.refined(state)
    assert value == pytest.approx(fine.membrane_force[..., 0].min())
    assert value == pytest.approx(where(state))


def test_end_force_checks_distinguish_section_averages_from_the_corner(study):
    from benchmarks.wavelet.end_force import assess, measure

    base = study.drawing(study.Case(elements=48)).remesh(cluster={"wall": "both"})
    radius = base._mesh.reference[0, 0, 0]
    row = measure(base, 2 / radius, 36, study.Fit(reflect=True))
    assert row["start"] == pytest.approx(1e6, rel=1e-6)
    assert row["sections"] == pytest.approx([-1e6, -1e6], rel=2e-5)
    assert row["means"][:3] == pytest.approx(row["means"][3:], rel=1e-6)
    assert row["corners"][:4] == pytest.approx(row["corners"][4:], rel=1e-6)
    assert row["quadrature"] < 1e-6
    passing = dict(row, imbalance=1e-7, change=dict(means=1e-4, corners=1e-4))
    degree = dict(passing, change=dict(means=1e-3, corners=0.04))
    history = [row, passing, passing]
    checks = assess(history, [degree])
    assert checks["means"] and not checks["corners"]
    assert not assess(history, [dict(degree, imbalance=2e-6)])["means"]
    assert not assess(history, [dict(degree, quadrature=2e-6)])["means"]


def test_separate_polynomial_and_reach_checks(study):
    import json
    from dataclasses import replace

    from tensyl import Accuracy, Probe
    from tensyl.shells.analysis.linear_check import replay
    from tensyl.shells.analysis.linear_selection import select

    base = study.drawing(study.Case(elements=2))
    fit = study.Fit(stock=4, panel=4, reflect=True)
    probes = {"panel": Probe("wall", "N11", u=0.5, theta=0.4, region="acreage")}
    control = Accuracy(max_order=18, guard=1, stability=0.5, output=0.5, force=0.1)
    opts = dict(start=6, max_splits=2, max_degree=6, max_solves=14)

    def initial(trial, **limits):
        return select(
            base,
            study.INCREMENT,
            fit=trial,
            accuracy=control,
            probes=probes,
            section=("wall", 0.5),
            **limits,
        )

    stopped = initial(fit, **dict(opts, max_solves=13))
    assert stopped.reason == "solve_limit" and stopped.factor is None
    assert stopped.next_trial["axis"] == "longer" and stopped.next_trial["order"] == 18
    assert all(r["axis"] == "mesh" for r in stopped.history[:7])
    assert [r["axis"] for r in stopped.history[7:]] == [
        "stock",
        "stock",
        "panel",
        "panel",
        "both",
        "shorter",
    ]
    degree = stopped.restart(accuracy=control, **dict(opts, max_degree=5))
    assert degree.reason == "degree_limit" and degree.next_trial["fit"]["stock"] == 6
    assert len(degree.history) == 8 and degree.accepted is None
    stopped.history[2]["factor"] = -1
    complete = stopped.restart(accuracy=control, **opts)
    assert complete.factor > 0 and complete.accepted is complete.history[2]
    assert [r["reused"] for r in complete.history] == [True] * 13 + [False]
    assert complete.history[8]["previous"]["passed"] and complete.history[10]["previous"]["passed"]
    for row in complete.history[-7:]:
        assert row["candidate"]["passed"] and row["candidate"]["section"]["force_pass"]
        assert row["candidate"]["outputs"]["panel"]["passed"]
        assert row["elements"] == 8 and row["order"] == 18
    saved = json.loads(json.dumps(complete.history[-1]))
    mode, repeated = replay(base, study.INCREMENT, saved, probes=probes)
    assert mode.factor == pytest.approx(saved["factor"], rel=1e-9)
    assert repeated["values"] == pytest.approx(saved["values"])
    strict = complete.restart(accuracy=replace(control, stability=1e-8), **opts)
    assert strict.accepted is None and strict.reason == "refinement_limit"
    assert complete.restart(accuracy=control, **opts, band_limit=1).factor is None
    with pytest.raises(ValueError, match="supports"):
        initial(replace(fit, reach=0), **opts)
    with pytest.raises(ValueError, match="starting"):
        initial(fit, **dict(opts, max_degree=3))


@pytest.mark.parametrize("axis", ["stock", "panel", "both", "shorter"])
def test_local_failure_rechecks_the_new_mesh_before_acceptance(study, monkeypatch, axis):
    from tensyl import Accuracy
    from tensyl.shells.analysis import linear_selection

    original = linear_selection._compare

    def miss(old, new, *args):
        result = original(old, new, *args)
        if new["axis"] == axis and old["fit"]["stock"] == old["fit"]["panel"] == 4:
            result["passed"] = False
        return result

    monkeypatch.setattr(linear_selection, "_compare", miss)
    control = Accuracy(max_order=18, guard=1, stability=0.5, output=0.5)
    opts = dict(
        start=6,
        max_splits=2,
        max_degree=8,
        max_solves=15,
    )
    stopped = linear_selection.select(
        study.drawing(study.Case(elements=2)),
        study.INCREMENT,
        fit=study.Fit(stock=4, panel=4, reflect=True),
        accuracy=control,
        **opts,
    )
    assert stopped.factor is None and stopped.reason == "solve_limit"
    assert stopped.history[-1]["axis"] == "mesh" and stopped.history[-1]["level"] == 0
    fit = stopped.next_trial["fit"]
    assert fit["stock"] == (6 if axis in ("stock", "both") else 4)
    assert fit["panel"] == (4 if axis == "stock" else 6)
    completed = stopped.restart(accuracy=control, **dict(opts, max_solves=28))
    assert completed.factor and completed.accepted["fit"] == fit
    assert completed.history[16]["reused"]


def test_angular_limit_keeps_the_rejected_field_before_local_retry(study, monkeypatch):
    from dataclasses import replace

    from tensyl import Accuracy
    from tensyl.shells.analysis import linear_selection

    original = linear_selection.check

    def incomplete(*args, **kwargs):
        result = original(*args, **kwargs)
        if kwargs["fit"].stock == 3 and result.reason == "compared":
            return replace(result, reason="angular_limit", next_mesh=(2, 24))
        return result

    monkeypatch.setattr(linear_selection, "check", incomplete)
    accuracy = Accuracy(max_order=18, guard=1, stability=0.5, output=0.5)
    initial = linear_selection.select(
        study.drawing(study.Case(elements=2)),
        study.INCREMENT,
        fit=study.Fit(stock=3, panel=3, reflect=True),
        accuracy=accuracy,
        start=6,
        max_splits=2,
        max_solves=7,
        max_degree=9,
    )
    assert initial.reason == "solve_limit" and initial.factor is None
    assert initial.next_trial["fit"]["stock"] == 6 and initial.next_trial["fit"]["panel"] == 7
    assert initial.history[-1]["retry"]["reason"] == "angular_limit"
    assert initial.history[-1]["fit"]["stock"] == 3
    limited = initial.restart(accuracy=accuracy, start=6, max_splits=2, max_solves=21, max_degree=8)
    assert limited.reason == "angular_limit" and limited.accepted is None
    new = limited.restart(accuracy=accuracy, start=6, max_splits=2, max_solves=21, max_degree=9)
    assert new.factor and new.accepted["fit"] == initial.next_trial["fit"]
    assert max(r["order"] for r in new.history) == 18
    assert sum(r["reused"] for r in new.history) == 7


def test_proportional_compression_repeats_every_decision_without_crossing_drawings(study):
    from dataclasses import replace

    from tensyl import Accuracy, Probe
    from tensyl.shells.analysis.linear_sweep import compression

    opts = dict(
        start=6,
        max_splits=2,
        max_degree=6,
        max_solves=14,
        fit=study.Fit(stock=4, panel=4, reflect=True),
        probes={
            "panel": Probe("wall", "N11", u=0.5, theta=0.4, region="acreage"),
            "axial": Probe("wall", "axial", u=1, theta=0.0),
        },
        accuracy=Accuracy(max_order=18, guard=1, stability=0.5, output=0.5, force=0.1),
        section=("wall", 0.5),
    )
    first = study.INCREMENT
    second = replace(first, name="second", axial_force=-2.68e6)
    base = study.drawing(study.Case(elements=2))
    result = compression(base, [first, second, first], **opts)
    a, b, c = result.readings
    assert a == c and len(result.reference.history) == 14
    assert b.factor == pytest.approx(a.factor / 2.68)
    assert a.pickup == b.pickup
    fresh = compression(study.drawing(study.Case(elements=2)), [second], **opts)
    (control,) = fresh.readings
    assert b.factor == pytest.approx(control.factor, rel=1e-9)
    assert b.interval == pytest.approx(control.interval, rel=1e-9)
    assert b.values == pytest.approx(control.values, rel=1e-9)
    assert b.start == pytest.approx(-second.axial_force)
    assert b.total == pytest.approx(control.total)
    assert b.support == pytest.approx(control.support, abs=1e-5)
    altered = compression(study.drawing(study.Case(elements=2, width=3.0)), [second], **opts)
    assert altered.readings[0].factor != pytest.approx(control.factor)
    partial = compression(base, [first, second], **dict(opts, max_solves=1))
    for item in partial.readings:
        assert item.factor is None and item.reason == "solve_limit" and item.interval is None
    for change in (
        {"pressure": 1.0},
        {"delta_temperature": 1},
        {"axial_force": 1e5},
        {"caps": False},
    ):
        with pytest.raises(ValueError, match="compressive"):
            compression(base, [first, replace(second, **change)], **opts)
    with pytest.raises(ValueError, match="probes"):
        compression(
            base, [first], **dict(opts, probes={"strain": Probe("wall", "strain11", u=0.5)})
        )


def test_sweep_timing_requires_complete_checks_on_each_load(study):
    from importlib import import_module

    timing = import_module("benchmarks.wavelet.batch_time")
    archived = {(r["width"], r["thickness"]): r for r in timing.rows("fold/batch")}
    # Exercise the scorer with the existing single traversals. Synthetic
    # times isolate indexing of the warm pairs from setup and cold starts.
    pairs: list[dict] = []
    for i in range(-1, 21):
        drawing = timing.drawing(i)
        sample = archived[drawing.width, drawing.thickness]
        for method in timing.METHODS:
            group = [sample["grouped"]] if method == "shared" else sample["separate"]
            trials = [dict(r, seconds=100 if i < 1 else 1) for r in group]
            pairs.append(
                dict(**sample, method=method, repeat=i, results=trials, process_peak_bytes=100)
            )
    score = timing.score(pairs)
    assert score["ratio"] == score["low"] == score["high"] == 0.25
    assert score["shared"]["cold_s"] == 100
    with pytest.raises(ValueError, match="twenty"):
        timing.score(pairs[:-1])
    pairs[-1]["results"][0]["selection"] = None
    with pytest.raises(ValueError, match="refinement"):
        timing.score(pairs)
