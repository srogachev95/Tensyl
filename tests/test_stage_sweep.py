"""Drawing IDs survive failures and reordering in stage studies."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tests.test_stage_fluids import tank


def test_design_replay_and_failed_drawing():
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    s = m.designs(
        {
            "dome": ts.SkinSweep(
                m.assembly.parts["dome"].section.wall, thickness=[0.01, -0.004, 0.015]
            )
        }
    )
    from tensyl.shells.analysis.designs import DesignSweep

    assert type(s) is DesignSweep
    c = ts.Case(name="service", cavities={"a": 1e5})
    peak = ts.Peak("dome", "N11", criterion="magnitude")
    result = s.solve(c, probes={"peak": peak}, candidates=[2, 1, 0], size=1)
    assert result["candidate"].to_list() == [2, 1, 0]
    assert result["converged"].to_list() == [True, False, True]
    assert result["diagnostic"][1]
    design = s.design(2)
    assert design._mesh.shape is m._mesh.shape
    assert design._mesh.abd is not m._mesh.abd
    np.testing.assert_allclose(result["peak"][0], peak(design.solve(c)), rtol=1e-9)
    test = ts.Action("upper", axial=-1.0e4)
    values = s.capability(test, orders=[0, 1], steps=1, size=2)
    assert values["bound"].to_list() == [-1e4, None, -1e4]
    for i in (0, 2):
        assert s.design(i).capability(test, orders=[0, 1], steps=1).status == values["status"][i]


def test_stage_sweep_checks_the_updated_tangent_and_retains_its_orders():
    from tests.test_accuracy import models

    _, template = models()
    stage = template.fourier([0, 3])
    sweep = stage.designs(
        {"b": ts.SkinSweep(stage.assembly.parts["b"].section.wall, thickness=[0.02, 0.023])}
    )
    case = ts.Case(name="pull")
    action = ts.Action("b.end", axial=1e4)
    rows = sweep.solve(case, loads={case.name: [action]}, orders=range(5))
    assert rows["orders_positive"].to_list() == [True, True]
    assert rows["checked_orders"].to_list() == [list(range(5))] * 2
    for i in range(2):
        design = sweep.design(i)
        state = design.solve(case, loads=[action])
        check = state.stability(accuracy=ts.Accuracy(max_order=4))
        assert check.blocks == (tuple(range(5)),)
        assert check.residual < 1e-8
        wide = design.fourier(range(5)).solve(case, loads=[action])
        assert check.positive_definite == wide.positive_definite
        with pytest.raises(ValueError, match="equilibrium orders"):
            state.stability(orders=[0, 1])


def test_service_screen_separates_order_two_and_open_rim():
    from tests.test_stage_capability import fixture

    model, test = fixture()
    run = model.capability(test, orders=range(5))
    assert run.event.state.stability(orders=range(5)).positive[2] is False
    assert run.last_stable.state.stability(orders=range(5)).positive_definite
    stage = tank().prepare(supports={"base": ts.Edge.clamped()})
    open_rim = stage.solve(ts.Case(name="open", walls={"dome": -1e4}))
    assert open_rim.stability(orders=[0, 1]).positive_definite is None


def test_failed_screen_keeps_equilibrated_readings():
    from tests.test_accuracy import models

    _, stage = models()
    model = stage.fourier((0, 3))
    sweep = model.designs(
        {"b": ts.SkinSweep(model.assembly.parts["b"].section.wall, thickness=[0.02])}
    )
    case = ts.Case(name="pull")
    action = ts.Action("b.end", axial=3e3)
    seam = ts.Probe("b", "N11", u=0.5, region="seam")
    data = sweep.solve(case, loads={"pull": [action]}, probes={"seam": seam}, orders=[0, 1])
    row = data.row(0, named=True)
    assert row["status"] == "error" and not row["converged"]
    assert "equilibrium orders" in row["diagnostic"] and row["orders_positive"] is None
    assert row["seam"] == pytest.approx(seam(model.solve(case, loads=[action])), rel=1e-8)


def test_landed_neighbors_preserve_every_candidate_and_case(monkeypatch):
    from tensyl.shells.analysis import matrix_free
    from tests.test_accuracy import models

    template, _ = models(contrast=1.0001)
    gauges = np.linspace(0.019999, 0.020001, 12)
    sweep = template.designs(
        {"b": ts.SkinSweep(template.assembly.parts["b"].section.wall, thickness=gauges)}
    )
    case = ts.Case(name="service", axial_force=-2e5)
    accuracy = ts.Accuracy(max_pairs=4)
    probe = ts.Probe("b", "N11", u=0.5, region="seam")
    orders = range(13)
    expected = []
    for i in range(len(sweep)):
        s = sweep.design(i).solve(case, accuracy=accuracy, probes={"seam": probe})
        expected.append((probe(s), s.stability(orders=orders).ratio))

    original = matrix_free.CoupledTangent.minimum
    checks = []

    def record(op, **kwargs):
        result = original(op, **kwargs)
        checks.append((kwargs.get("near"), result))
        return result

    monkeypatch.setattr(matrix_free.CoupledTangent, "minimum", record)
    for ids in (range(12), range(11, -1, -1), np.random.default_rng(7).permutation(12)):
        checks.clear()
        rows = sweep.solve(
            case, accuracy=accuracy, probes={"seam": probe}, orders=orders, candidates=ids, size=12
        )
        assert rows["candidate"].to_list() == list(ids)
        assert rows["converged"].all(), rows["diagnostic"]
        assert rows["orders_positive"].all()
        assert len(checks) == 12
        assert checks[0][0] is None
        assert all(checks[i][0] is checks[i - 1][1] for i in range(1, 12))
        np.testing.assert_allclose(rows["seam"], [expected[i][0] for i in ids], rtol=1e-9)
        np.testing.assert_allclose(
            [check.ratio for _, check in checks], [r for _, r in expected], rtol=1e-9
        )


def test_landed_gauges_follow_thickness_when_density_is_unknown(monkeypatch):
    from tests.test_accuracy import models

    template, _ = models(contrast=1.0001)
    wall = ts.Skin(thickness=0.02, material=ts.IsotropicMaterial(70e9, 0.25))
    gauges = [0.02, 0.020001, 0.019999, 0.02]
    sweep = template.designs({"b": ts.SkinSweep(wall, thickness=gauges)})
    design = sweep.design
    visited = []

    def record(i):
        visited.append(i)
        return design(i)

    monkeypatch.setattr(sweep, "design", record)
    ids = [1, 3, 2, 0]
    rows = sweep.solve(
        ts.Case(name="service", axial_force=-2e5), candidates=ids, accuracy=ts.Accuracy(max_pairs=4)
    )
    assert rows["converged"].all(), rows["diagnostic"]
    assert np.isnan(rows["mass"].to_numpy()).all()
    assert rows["candidate"].to_list() == ids
    assert visited == [2, 3, 0, 1]


def test_landed_iterative_fallback_starts_each_design_independently(monkeypatch):
    from tensyl.shells.analysis.matrix_free import CoupledTangent
    from tests.test_accuracy import models

    template, _ = models(contrast=1.0001)
    sweep = template.designs(
        {"b": ts.SkinSweep(template.assembly.parts["b"].section.wall, thickness=[0.02, 0.020001])}
    )
    minimum = CoupledTangent.minimum
    checks = []

    def record(op, **kwargs):
        check = minimum(op, **kwargs)
        checks.append((kwargs.get("near"), check.bound))
        return check

    monkeypatch.setattr(CoupledTangent, "bands", lambda self, **kwargs: None)
    monkeypatch.setattr(CoupledTangent, "minimum", record)
    rows = sweep.solve(
        ts.Case(name="service", axial_force=-2e5),
        orders=range(13),
        accuracy=ts.Accuracy(max_pairs=4),
    )
    assert rows["converged"].all(), rows["diagnostic"]
    assert rows["orders_positive"].all()
    assert checks == [(None, None), (None, None)]


def test_frozen_gauges_reuse_certified_families(monkeypatch):
    import importlib
    from pathlib import Path

    from tensyl.shells.analysis import _stage_sweep, prestress

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    w = importlib.import_module("weld_lands")
    gauges = np.linspace(0.20, 0.40, 12)

    def prepare(gauge):
        wall = w.drawing("inward", thickness=gauge, order=12, elements=4)
        return wall.base.fourier(orders=wall.orders, enrichment="fixed")

    def solve(gauge):
        state = prepare(gauge).solve(w.INCREMENT, geometry="linear")
        return state.linear_buckling(orders=range(13)).reciprocal

    expected = [solve(t) for t in gauges]
    original = prestress.lowest
    warm = []

    def record(*args, **kwargs):
        warm.append(kwargs.get("start") is not None)
        return original(*args, **kwargs)

    monkeypatch.setattr(prestress, "lowest", record)
    for idx in (range(12), range(11, -1, -1), np.random.default_rng(9).permutation(12)):
        warm.clear()
        modes = _stage_sweep.frozen(
            gauges[list(idx)], prepare, w.INCREMENT, range(13), lambda m: (m.bound, m.reciprocal)
        )
        assert all(bound is not None for bound, _ in modes)
        np.testing.assert_allclose([mu for _, mu in modes], [expected[i] for i in idx], rtol=1e-9)
        assert warm == [False] * 4 + [True] * 44
