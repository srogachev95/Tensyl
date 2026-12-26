"""The trial space can break rotational symmetry even on an unloaded datum."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tests.test_accuracy import models
from tests.test_stage_capability import fixture


def test_automatic_common_cap_search_includes_order_two():
    model, test = fixture()
    result = model.capability(test, accuracy=ts.Accuracy(max_order=6))
    assert result.status == "instability", result.diagnostic
    assert result.convergence.resolved
    assert result.modes[0].order == 2
    assert result.critical == pytest.approx(-258619, rel=1e-4)
    assert result.orders == tuple(range(7))
    truncated = model.capability(test, accuracy=ts.Accuracy(max_order=2))
    assert truncated.status == "unresolved"
    assert truncated.event is not None and truncated.critical is None


def test_uniform_limit_reaches_both_topologies_and_checks_all_families():
    chain, stage = models()
    opts = ts.Accuracy(max_order=8, max_pairs=8)
    load = ts.Case(name="compression", axial_force=-1e5, caps=True)
    state = chain.solve(load, accuracy=opts, geometry="linear")
    estimate = state.linear_buckling(accuracy=opts)
    assert estimate.orders == tuple(range(9))
    assert estimate.convergence.history[-1]["equilibrium_orders"] == [0, 3, 6]
    assert np.isfinite(estimate.reciprocal)
    pressure = ts.Case(name="cap", walls={"b": 0.0}, ends={"b.start": "closed", "b.end": "closed"})
    bound = stage.capability(
        ts.Action("b.end", axial=-1e5), preload=pressure, accuracy=ts.Accuracy(max_order=4), steps=1
    )
    assert bound.status == "tested_bound", bound.diagnostic
    assert bound.convergence.resolved
    assert bound.bound == -1e5
    assert bound.orders == tuple(range(5))


def test_repeated_trace_and_direct_search_are_coupled():
    chain, _ = models()
    case = ts.Case(name="compression", axial_force=-1e5, caps=True)
    control = ts.Accuracy(max_order=12, max_pairs=4)
    path = chain.trace(case, accuracy=control, steps=2)
    assert path.points[-1].solution().model.orders == (0, 3, 6, 9, 12)
    assert path.convergence.resolved
    assert path.buckling().status == "no_loss_sampled"
    result = chain.buckling(case, accuracy=control, intervals=2)
    assert result.lower_state.model.orders == (0, 3, 6, 9, 12)
    assert result.status == "no_loss_sampled"
    fixed = result.lower_state.model.buckling(case, accuracy=control, intervals=2)
    assert fixed.convergence.resolved
    assert fixed.status == result.status
    assert fixed.orders == result.orders


@pytest.mark.parametrize("enrichment", ["off", "fixed"])
def test_patterned_installed_restraint_can_widen_at_same_reference_load(enrichment):
    from tests.test_pads import sleeve

    model, action = sleeve(0.23)
    narrow = model.fourier(range(3), enrichment=enrichment, loads=[action])
    installed = narrow.solve(loads=[action])
    cut = narrow.extract("b", state=installed)
    wide = cut.fourier(range(5))
    ref = wide.restraint.reference
    direct = narrow.extract("b", state=installed, orders=range(5))
    assert direct.orders == wide.orders
    np.testing.assert_allclose(direct.solve().q, wide.solve().q, rtol=1e-10, atol=1e-13)
    assert ref.loads == (action,)
    np.testing.assert_allclose(wide.solve().q, ref.q[wide.restraint.index], atol=1e-12)
    # Affine condensation must freeze, including off-diagonal Fourier work.
    K = wide.restraint.matrix().copy()
    delta = ts.Action("b.end", axial=1.0)
    local = wide.solve(loads=[delta])
    complete = ref.model.solve(loads=[action, delta], initial=ref)
    np.testing.assert_allclose(local.q, complete.q[wide.restraint.index], rtol=1e-5, atol=1e-11)
    assert (wide.restraint.matrix() - K).nnz == 0


def test_linear_stage_coupling_and_sparse_pencil():
    from dataclasses import replace

    chain, _ = models()
    panel = replace(chain.assembly.parts["b"], elements=7)
    stage = ts.Assembly({"b": panel}, rings={}).prepare(
        supports={
            "b.start": ts.Edge.clamped(),
            "b.end": ts.Edge(radial=True, circumferential=True, rotation=True),
        }
    )
    action = ts.Action("b.end", axial=-1e9)
    pre = ts.Case(name="cap", walls={"b": 0.0}, ends={"b.start": "closed", "b.end": "closed"})
    trial = stage.capability(action, orders=range(8), method="linear", preload=pre)
    uniform = ts.Assembly({"b": replace(panel, regions=())}, rings={}).prepare(
        supports=stage.supports
    )
    ref = uniform.capability(action, orders=range(8), method="linear", preload=pre)
    assert ref.status == trial.status == "linear_estimate", trial.diagnostic
    assert trial.prediction == pytest.approx(ref.prediction, rel=1e-6)
