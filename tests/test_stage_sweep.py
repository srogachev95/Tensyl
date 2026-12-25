"""Drawing IDs survive failures and reordering in stage studies."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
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
