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
