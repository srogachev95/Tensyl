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
