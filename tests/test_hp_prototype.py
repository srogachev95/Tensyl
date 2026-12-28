"""A complete polynomial circle and its independent sector phases must agree."""

from base64 import b64decode
from copy import copy
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")
pytest.importorskip("polars")


@pytest.fixture(scope="module", autouse=True)
def benchmark_imports():
    with pytest.MonkeyPatch.context() as paths:
        paths.syspath_prepend(str(Path(__file__).parents[1]))
        yield


def test_polynomial_partition_and_transfer():
    from benchmarks.hp import cases, field

    base, _ = cases.barrel(4)
    coarse = field.prepare(base, (4,)).space
    fine = field.prepare(base, (6, 6), cuts=(0.5,), stock=5).space
    assert coarse.orders == (0,) and coarse.width == 6 and fine.width == 14
    np.testing.assert_allclose(fine.project.T @ fine.phi[:, 0], np.eye(fine.width), atol=1e-12)
    theta = np.linspace(-np.pi, np.pi, 101)
    q = np.arange(1.0, coarse.width + 1)
    np.testing.assert_allclose(
        fine.at(theta) @ fine.transfer(coarse, q), coarse.at(theta) @ q, atol=1e-7
    )
    np.testing.assert_allclose(
        fine.at(fine.knots, side="left")[:, :2], fine.at(fine.knots)[:, :2], atol=1e-10
    )
    with pytest.raises(ValueError, match="Tile"):
        field.Polynomial(fine.intervals[1:], repeat=6)
    with pytest.raises(ValueError, match="refinement"):
        coarse.transfer(fine, np.ones(fine.width))


@pytest.mark.parametrize("drawing", ["barrel", "dome"])
def test_cyclic_against_unsplit_circle(drawing):
    from benchmarks.hp import cases, field

    from tensyl.shells.analysis.coupled import bind_space

    base, load = getattr(cases, drawing)(4)
    sector = field.prepare(base, (4,), stock=3)
    full = copy(base)
    full.enrichment = "off"
    full.pattern_loads = ()
    bind_space(full, base, sector.space.extend((0,), 1, 1))
    assert full.width == sector.width * sector.repeats
    state = sector.solve(load, geometry="linear")
    cyclic = state.linear_buckling(orders=(0,))
    reference = full.solve(load, geometry="linear").linear_buckling(orders=(0,))
    assert {f.phase for f in cyclic.families} == set(range(sector.repeats // 2 + 1))
    assert cyclic.factor == pytest.approx(reference.factor, rel=1e-6)
    assert state.reactions[:, 0, 0].sum() == pytest.approx(0, abs=1.0e-5)
    if drawing == "dome":
        assert state.case.pressure < 0 and state.reactions[0, 0, 0] < 0
    else:
        assert state.case.axial_force < 0 and abs(state.reactions[0, 0, 0]) < 1e-5


def test_pressure_turn_and_inspection():
    from benchmarks.hp import adapt, cases, study

    trial, result, state = adapt.trace(cases.dome, 12, adapt.Mesh(4, (6,)), 0.35)
    assert trial.record["event"] == "turn"
    assert 2.79 < result.factor < 2.82
    left, right = trial.record["work"]
    assert left > 0 > right
    assert adapt.compare(trial, trial)["passed"]
    other = adapt.Trial(dict(trial.record, phase=1), trial.motion)
    assert not adapt.compare(trial, other)["passed"]
    (mode,) = result.modes
    view = study.mode_view("Dome", result, mode, 0, "test")
    assert view["initialField"] == "normal"
    assert len(view["landEdges"]) == 20
    # Reconstruct the same coefficient expansion the offline viewer uses.
    width = view["columns"]
    values = np.frombuffer(b64decode(view["basis"]), "<f8").reshape(-1, width)
    q = np.frombuffer(b64decode(view["parts"][0]["coefficients"]), "<f8")
    shown = np.einsum("ak,ick->aic", values, q.reshape(-1, 3, width))
    np.testing.assert_allclose(shown[::2], trial.motion, atol=1e-10)
    assert state.case.pressure < 0


def test_wet_common_dome():
    from benchmarks.hp import cases, field, study

    base, load = cases.stage(1)
    ref = base.solve(load)
    state = field.prepare(base, (4, 4), cuts=(0.5,)).solve(load)
    np.testing.assert_allclose(state.q[:, 0], ref.q[:, 0], atol=1e-10)
    np.testing.assert_allclose(state.q[:, 1:], 0.0, atol=1e-10)
    assert state.pressure("dome", u=0.5)["total"] < 0
    assert 2 * np.pi * state.connection("skirt.start").reaction[0, 0] == pytest.approx(
        90206.55, rel=0.001
    )
    assert any(row["part"] == "dome" for row in study.strength(state))


def test_report_change_of_family_and_refuse_a_disputed_winner(monkeypatch):
    from benchmarks.hp import adapt

    def run(drawing, n, mesh, step):
        split = mesh in (adapt.CHECKS[1], adapt.HIGHER)
        phase = 3 if split and n >= 48 else 0
        if mesh == adapt.HIGHER and drawing == "disputed":
            phase = 0
        factor = 2.0 if mesh in (*adapt.CHECKS, adapt.HIGHER) else 2.1
        info = dict(factor=factor, phase=phase, sectors=6, event="bifurcation")
        return adapt.Trial(info, np.ones((12, n + 1, 3))), phase, mesh

    monkeypatch.setattr(adapt, "trace", run)
    history = []
    result, mesh, coarse = adapt.solve("barrel", history.append)
    assert (result, mesh, coarse) == (3, adapt.CHECKS[1], 0)
    assert any("final_angular" in row and not row["final_angular"]["passed"] for row in history)
    with pytest.raises(ArithmeticError, match="unresolved"):
        adapt.solve("disputed", history.append)


@pytest.mark.parametrize("drawing", ["barrel", "dome"])
@pytest.mark.parametrize("method", ["hp", "enriched"])
def test_mirror_compression_and_pressure(drawing, method):
    from dataclasses import replace

    from benchmarks.hp import cases, race

    from tensyl.shells.system import reflection

    base, load = getattr(cases, drawing)(8)
    model, orders = race.prepare(base, method, 1, drawing == "barrel")
    assert reflection.axis(model, load) is not None
    state = model.solve(load, geometry="linear")
    reduced = state.linear_buckling(orders=orders)
    assert reduced.factor_interval is not None
    assert any(f.paired for f in reduced.families)
    model.enrichment = replace(model.enrichment, reflect=False)
    reference = state.linear_buckling(orders=orders)
    assert not any(f.paired for f in reference.families)
    assert reduced.factor == pytest.approx(reference.factor, rel=1e-7)
    assert {f.phase for f in reduced.families} == set(range(model.repeats // 2 + 1))


def test_polynomial_release_and_mirror_limits():
    from benchmarks.hp import cases, field

    from tensyl.shells.system import reflection

    base, load = cases.barrel(4)
    model = field.prepare(base, (5, 5), cuts=(0.25,), sharp=True, reflect=True)
    assert reflection.axis(model, load) is None
    assert model.space.released == 2
    with pytest.raises(ValueError, match="linear geometry"):
        model.solve(load)
    fine = field.prepare(base, (7, 7), cuts=(0.25,), sharp=True, stock=6)
    q = np.random.default_rng(43).normal(size=model.width)
    theta = np.linspace(0, 2 * np.pi, 127)
    np.testing.assert_allclose(
        fine.space.at(theta) @ fine.space.transfer(model.space, q),
        model.space.at(theta) @ q,
        atol=1e-7,
    )
    with pytest.raises(ValueError, match="released stock"):
        field.prepare(base, (7, 7), cuts=(0.25,)).space.transfer(model.space, q)
    with pytest.raises(ValueError, match="cylinder"):
        field.prepare(cases.dome(4)[0], (5,), sharp=True)
    with pytest.raises(ValueError, match="explicit angular"):
        field.equilibrium(base, load)


def test_smooth_tube_needs_nonconstant_perturbations():
    from dataclasses import replace

    from benchmarks.hp import cases, controls, field

    import tensyl as ts

    base, load = cases.downcomer(12)
    with pytest.raises(ValueError, match="explicit angular"):
        field.equilibrium(base, replace(load, loads=(ts.BendingMoment(moment=1e3),)))
    coarse = controls.tube("hp", 12, 4)
    hp = controls.tube("hp", 12, 8)
    ref = controls.tube("fourier", 12, 16)
    assert hp.record["pressure_Pa"] < 0
    assert hp.record["lobes"] == ref.record["lobes"] == 3
    assert not controls.adapt.compare(coarse, ref)["passed"]
    assert controls.adapt.compare(hp, ref)["overlap"] > 0.999999
    assert hp.record["factor"] == pytest.approx(ref.record["factor"], rel=1e-7)


def test_registered_imperfections_are_not_copied():
    from benchmarks.hp import cases, field, imperfections

    base, _ = cases.downcomer(4)
    space = field.prepare(base, (8,), sectors=8).space
    x = np.linspace(0, 2 * np.pi, 144, endpoint=False)
    u = np.linspace(0, 1, 9)
    y = (1 + u[:, None] ** 2) * (0.0002 + 0.001 * np.cos(2 * x))
    scan = imperfections.fit(space, u, x, y)
    assert scan.space.repeat == 1
    np.testing.assert_allclose(scan.at(u, x), y, atol=1e-9)
    np.testing.assert_allclose(scan.at([0.5], [0, 2 * np.pi], du=1), 0.0012, atol=1e-9)
    np.testing.assert_allclose(scan.at([0.5], [0, 2 * np.pi], dtheta=1), 0, atol=1e-9)
    with pytest.raises(ValueError, match="scan density"):
        imperfections.fit(space, u, x[::8], y[:, ::8])
    with pytest.raises(ValueError, match="gap"):
        imperfections.fit(space, u, x[:-10], y[:, :-10])
    coarse, _, fine = imperfections.example()
    assert fine["maximum_m"] < coarse["maximum_m"] / 100
    assert fine["depth_m"][0] == pytest.approx(0.0012, abs=1e-7)
    assert np.max(np.abs(fine["depth_m"][1:])) < 1e-7


def test_adaptive_cost_includes_discarded_shapes():
    from benchmarks.hp import adapt, race

    seen = []

    def run(n, i, step):
        seen.append((n, i, step))
        info = dict(factor=1, phase=0 if i < 2 else 3, sectors=6, event="bifurcation")
        return adapt.Trial(info, np.ones((12, n + 1, 3)))

    history = []
    result = race.refine(run, True, history.append)
    assert result.record["phase"] == 3
    assert seen[-1] == (96, 3, 0.15)
    assert not next(row["angular"] for row in history if "angular" in row)["passed"]


@pytest.mark.parametrize("drawing", ["barrel", "dome"])
def test_separated_linear_integral_and_export(drawing):
    from benchmarks.hp import cases, race, report

    from tensyl.shells.solve.metric import Metric
    from tensyl.shells.system import action

    base, load = getattr(cases, drawing)(5)
    model, orders = race.prepare(base, "hp", 1, drawing == "barrel")
    projection = model._projection
    reference = base._args(load, 0.0)
    q = np.zeros((5, 12 * model.width))
    exact = projection.derivatives(q, reference, 0.0)[1]
    assembled = action.linear_elements(projection, reference)
    assert np.linalg.norm(exact - assembled) < 1e-12 * np.linalg.norm(exact)
    if drawing == "dome":
        old = Metric(base, load, orders, space=model.space)
        fast = Metric(base, load, orders, space=model.space, separate=True)
        v = np.random.default_rng(63).normal(size=fast.size)
        np.testing.assert_allclose(old.expand(v), fast.expand(v), atol=1e-9)
    trial = race.buckle(drawing, "linear", "hp", 5, 1, 0)
    view = report.mode_view(drawing, "linear", "hp", trial.record, trial.motion, 1.0)
    basis = np.frombuffer(b64decode(view["basis"]), "<f8").reshape(view["angles"], -1)
    q = np.frombuffer(b64decode(view["parts"][0]["coefficients"]), "<f8")
    shown = np.einsum("ak,ick->aic", basis, q.reshape(-1, 3, view["columns"]))
    np.testing.assert_allclose(shown, trial.motion, atol=1e-10)


def test_smooth_pressure_path_keeps_the_pair():
    from benchmarks.hp import adapt, controls

    hp = controls.tube_path("hp", 12, 8, 0.2)
    ref = controls.tube_path("fourier", 12, 16, 0.2)
    assert hp.record["phase"] == 3
    assert hp.record["work"][0] > 0 > hp.record["work"][1]
    assert adapt.compare(hp, ref)["passed"]


def test_sector_phase_is_not_the_lobe_count():
    from benchmarks.hp import adapt, controls

    ref = controls.tube("fourier", 24, 24, length=12)
    coarse = controls.tube("hp", 24, 4, length=12)
    fine = controls.tube("hp", 24, 12, length=12)
    assert fine.record["phase"] == 1
    assert fine.record["lobes"] == ref.record["lobes"] == 7
    assert not adapt.compare(coarse, ref)["passed"]
    assert adapt.compare(fine, ref)["overlap"] > 0.999999
    assert fine.record["factor"] == pytest.approx(ref.record["factor"], rel=1e-7)
