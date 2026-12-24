"""Check fixed-order implicit sensitivities against fully re-equilibrated changes."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
from tests.test_pads import sleeve
from tests.test_patterned_stage import models


@pytest.mark.parametrize("geometry", ["linear", "nonlinear"])
def test_stage_gradients_match_independent_resolves(geometry):
    _, graph = models()
    base = graph.fourier((0, 3, 6))
    opts = dict(geometry=geometry, loads=[ts.Action("wall.end", axial=2e5)])
    state = base.solve(**opts)
    p = ts.Probe("wall", "N11", theta=0.5, u=0.34, region="doubler")
    variables = ("wall.doubler.span", "wall.doubler.thickness", "wall.thickness")
    report = state.linearize({"n": p}, wrt=variables)
    assert report.residual < 1e-8
    for k in variables:
        x = base.dimensions[k]
        h = x * 1e-4
        a, b = (base.resize({k: x + s * h}) for s in (-1, 1))
        expected = (p(b.solve(**opts)) - p(a.solve(**opts))) / (2 * h)
        assert report.gradient("n")[k] == pytest.approx(expected, rel=3e-5)
        assert base.mass_gradient()[k] == pytest.approx(
            (b.assembly.mass - a.assembly.mass) / (2 * h), rel=1e-7
        )
    edge = ts.Probe("wall", "N11", theta=0.55, u=0.34)
    with pytest.raises(ValueError, match="moving region"):
        state.linearize({"n": edge}, wrt=variables[0])


def test_response_to_a_finite_pad_stiffness():
    base, action = sleeve(0.3)
    # Replace the matrix with a finite diagonal law so each coefficient
    # is an independent dimension and the two radii remain different.
    joint = ts.Ring(
        "a.end",
        "b.start",
        attachments={
            "b.start": ts.Attachment(axial=3.0e8, pattern=ts.Pattern(count=4, span=0.3, angle=0.3))
        },
    )
    model = (
        ts.Assembly(base.assembly.parts, rings={"joint": joint})
        .prepare(supports=base.supports)
        .fourier(range(5))
    )
    s = model.solve(loads=[action])
    assert "traction_axial" in s.joints(angles=6).columns
    p = ts.Probe("b", "axial", theta=0.5, u=0.45)
    for key in ("attachments.joint.b.start.axial", "attachments.joint.b.start.angle"):
        result = s.linearize({"x": p}, wrt=key)
        x = model.dimensions[key]
        a, b = (model.resize({key: x * f}).solve(loads=[action]) for f in (0.9999, 1.0001))
        np.testing.assert_allclose(
            result.jacobian[0, 0], (p(b) - p(a)) / (0.0002 * x), rtol=1e-4, atol=1e-20
        )
