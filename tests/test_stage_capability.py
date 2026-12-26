"""Stage hardware tests. Cap reference and mesh study in user-guide/continuation."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tests.test_stage_fluids import tank


def fixture(elements=12):
    cap = ts.Shell(
        surface=ts.SphericalCap(1.0, half_angle_rad=0.16),
        wall=ts.Wall(ts.Sheet(0.002, ts.IsotropicMaterial(70000000000.0, 0.3))),
        elements=elements,
    )
    m = ts.Assembly({"cap": cap}, rings={}).prepare(supports={"cap.end": ts.Edge.clamped()})
    return m, ts.DeltaPressure(
        target="cap", through=-400000.0, ends={"cap.end": "wall_only"}, reaction="cap.end"
    )


def test_first_loss_and_later_turns():
    m, test = fixture()
    s = m.capability(test, orders=range(5), continuation=22)
    assert s.status == "instability", s.diagnostic
    assert s.critical == pytest.approx(-258619, rel=1e-4)
    assert s.bracket[0] > s.bracket[1] and abs(np.diff(s.bracket)[0]) < 0.4
    assert s.modes[0].order == 2
    v = s.modes[0]
    assert v.work[0] > 0 > v.work[1]
    assert v.peaks["cap"][0] == 1
    np.testing.assert_allclose(v.slip("cap.end", theta=[0, 1]), 0, atol=1e-10)
    assert v.participation[0].participation == pytest.approx(1.0)
    np.testing.assert_allclose([v.load for v in s.turns][:2], [-343576, -304226], rtol=4e-4)
    assert s.event.state.pressure("cap", u=0.4)["total"] == pytest.approx(s.critical)


def test_fold_estimate_preload_and_bound():
    m, test = fixture()
    s = m.capability(test, orders=[0])
    assert s.status == "turning_point", s.diagnostic
    assert s.critical == pytest.approx(-343576, rel=4e-4)
    assert "order_at_search_boundary" in s.findings
    estimate = m.capability(test, orders=range(5), method="linear")
    assert estimate.status == "linear_estimate" and estimate.critical is None
    assert estimate.prediction == pytest.approx(-313642, rel=1e-3)
    load = ts.Case(name="preload", walls={"cap": -100000}, ends=test.ends)
    s = m.capability(test, orders=range(5), preload=load)
    assert s.critical == pytest.approx(-158627, abs=1)
    assert s.event.state.pressure("cap", u=0.5)["total"] == pytest.approx(-258627, abs=1)
    from dataclasses import replace

    hot = m.capability(test, preload=replace(load, walls={"cap": -265000}), orders=range(5))
    assert hot.status == "unstable_preload" and hot.critical is None
    bound = m.capability(replace(test, through=-50000), orders=range(5), steps=2)
    assert bound.bound == -50000 and bound.critical is None
    assert len(bound.table()) == 5


def test_open_rim_static_divergence():
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    with pytest.raises(ValueError, match="reaction"):
        m.fixture(ts.DeltaPressure(target="dome", through=-1e4))
    with pytest.raises(ValueError, match="reaction"):
        m.fixture(ts.DeltaPressure(target="dome", through=-1e4, reaction="common"))
    test = ts.DeltaPressure(target="dome", through=-9e6, reaction="base")
    assert m.fixture(test)["thrust"] == pytest.approx(9e6 * np.pi)
    s = m.capability(test, orders=range(6), steps=3)
    assert s.status == "static_divergence", s.diagnostic
    assert "static_only" in s.findings
    assert s.modes[0].left_residual < 1e-6
    assert sum(p.participation for p in s.modes[0].participation) == pytest.approx(1.0)
    assert s.event.state.connection("base").reaction[0, 0] * 2 * np.pi == pytest.approx(
        s.critical * np.pi * (1 + s.event.state.at("dome", u=1.0).radial) ** 2, rel=1e-7
    )
    lin = m.capability(test, orders=[0, 1], method="linear")
    assert lin.status == "unresolved" and lin.prediction is None


def test_mechanical_and_bending():
    m = (
        tank()
        .isolate("first")
        .prepare(supports={"base": ts.Edge.clamped(), "common": ts.Edge(radial=True)})
    )
    s = m.capability(ts.Action("common", axial=-35e6), orders=range(12), steps=4)
    assert s.status == "instability", s.diagnostic
    assert s.event.state.connection("base").reaction[0, 0] * 2 * np.pi == pytest.approx(
        -s.critical, rel=1e-8
    )
    b = m.fourier([0, 1]).capability(
        ts.Action("common", axial=2000, order=1), orders=[0, 1, 2], steps=1
    )
    assert b.bound == 2000
    assert b.last_stable.state.model.orders == (0, 1, 2)


def test_automatic_windows_keep_the_doubler_when_testing_a_bound():
    from dataclasses import replace

    from tensyl.shells.system.compact import Fit

    base, test = fixture(elements=3)
    cap = base.assembly.parts["cap"]
    land = ts.Land(
        wall=ts.Wall(ts.Sheet(0.00205, cap.wall.layers[0].material)),
        count=1,
        span=0.25,
        start=0.3,
        end=0.85,
    )
    stage = ts.Assembly({"cap": replace(cap, regions=(land,))}, rings={}).prepare(
        supports={"cap.end": ts.Edge.clamped()}
    )
    model = stage.fourier((0, 1), enrichment=Fit(stock=4, panel=4, sharp=False))
    result = model.capability(
        replace(test, through=-10000),
        steps=1,
        accuracy=ts.Accuracy(max_pairs=3, max_order=3, guard=1),
    )
    assert result.bound == -10000
    assert result.critical is None and result.bracket is None
    assert [h["orders"][-1] for h in result.convergence.history] == [2, 3]
    for row in result.convergence.history:
        assert row["equilibria"]
        for check in row["equilibria"]:
            for key in ("basis", "test_basis"):
                space = check[key]
                assert space["columns"] == 2 * len(space["orders"]) - 1 + 9
                assert space["intervals"] == model.space.record()["intervals"]


def test_recorded_doubler_turns_preserve_work_and_rejected_steps(monkeypatch):
    from importlib import import_module
    from pathlib import Path

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    rows = import_module("benchmarks.wavelet.review").rows("finite/cap")
    assert [(r["elements"], r["order"], r["degree"]) for r in rows] == [
        (5, 3, 4),
        (5, 5, 4),
        (5, 7, 4),
        (5, 9, 4),
        (5, 7, 5),
        (10, 7, 4),
        (20, 7, 4),
    ]
    for r in rows:
        assert r["status"] == "turning_point" and r["bound_pa"] is None
        assert r["bracket_pa"] == [r["last_stable_pa"], r["critical_pa"]]
        assert ("coupled_basis_edge" in r["findings"]) == (r["order"] < 7)
        assert r["rejected"] and all(message for _, message in r["rejected"])
        (mode,) = r["modes"]
        assert mode["work"][0] > 0 > mode["work"][1]
        assert mode["residual"] < 1e-7 and mode["order"] is None
    p = np.array([r["critical_pa"] for r in rows])
    assert max(abs(p[3:5] - p[2])) < 0.01
    assert 200 < p[5] - p[2] < 220
    assert 14 < p[6] - p[5] < 15
