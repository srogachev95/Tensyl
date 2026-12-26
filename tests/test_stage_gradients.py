"""Check fixed-order implicit sensitivities against fully re-equilibrated changes."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tests.test_pads import sleeve
from tests.test_patterned_stage import models


@pytest.mark.parametrize("geometry", ["linear", "nonlinear"])
def test_stage_gradients_match_independent_resolves(geometry):
    _, graph = models()
    base = graph.fourier((0, 3, 6))
    opts = dict(geometry=geometry, loads=[ts.Action("wall.end", axial=2e5)])
    state = base.solve(**opts)
    p = ts.Probe("wall", "N11", theta=0.5, u=0.34, region="doubler")
    variables = ("wall.doubler.span", "wall.doubler.skin_thickness", "wall.skin_thickness")
    report = state.linearize({"n": p}, wrt=variables)
    assert report.residual < 1e-8
    assert report.method == "adjoint"
    direct = state.linearize({"n": p}, wrt=variables, method="direct")
    np.testing.assert_allclose(report.jacobian, direct.jacobian, rtol=1e-8)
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


@pytest.mark.parametrize("geometry", ["linear", "nonlinear"])
def test_closed_barrel_doubler_gradient_matches_independent_resolves(geometry):
    _, graph = models()
    model = graph.fourier((0, 3, 6))
    case = ts.Case(
        name="proof", walls={"wall": 1e5}, ends={"wall.start": "closed", "wall.end": "closed"}
    )
    probe = ts.Probe("wall", "N11", theta=0.5, u=0.34, region="doubler")
    key = "wall.doubler.skin_thickness"
    report = model.solve(case, geometry=geometry).linearize({"n": probe}, wrt=key)
    x = model.dimensions[key]
    h = x * 1e-4
    a, b = (model.resize({key: t}).solve(case, geometry=geometry) for t in (x - h, x + h))
    assert report.gradient("n")[key] == pytest.approx((probe(b) - probe(a)) / (2 * h), rel=3e-5)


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


def test_stage_load_and_cavity_partials_replay_independently():
    from tests.test_stage_fluids import tank

    model = tank().prepare(supports={"base": ts.Edge.clamped()})

    def solve(p, f):
        return model.solve(
            ts.Case(
                "fill",
                cavities={"a": p, "b": ts.Pressure(pressure=45000)},
                loads=(ts.Action("upper", axial=f),),
            )
        )

    p, f = 80000.0, 3000.0
    state = solve(p, f)
    probe = ts.Probe("first", "N11", u=0.5)
    keys = ["cavities.a.pressure", "load.0.scale"]
    report = state.linearize({"force": probe}, wrt=keys)
    for name, dp, df in zip(keys, [p, 0.0], [0.0, f], strict=True):
        h = 1e-4
        values = [probe(solve(p + sign * h * dp, f + sign * h * df)) for sign in (-1, 1)]
        expected = (values[1] - values[0]) / (2 * h * (dp or 1.0))
        assert report.gradient("force")[name] == pytest.approx(expected, rel=1e-5)


def test_adjoint_uses_transposed_wall_pressure_tangent():
    from tests.test_stage_fluids import tank

    shell = ts.Shell(
        surface=ts.ConicalFrustum(1.0, 0.7, 2.0), wall=tank().parts["first"].wall, elements=6
    )
    model = ts.Assembly({"cone": shell}, rings={}).prepare(
        supports={"cone.start": ts.Edge.clamped(), "cone.end": ts.Edge()}
    )
    ends = {"cone.start": "wall_only", "cone.end": "wall_only"}

    def solve(scale):
        return model.solve(
            ts.Case(
                "open",
                walls={"cone": 2e5},
                ends=ends,
                loads=(ts.Action("cone.end", axial=50000 * scale),),
            )
        )

    state = solve(1.0)
    K = state.evaluation.tangent
    assert np.linalg.norm((K - K.T).data) > 1e3
    probes = {"x": ts.Probe("cone", "axial", u=1.0), "hoop": ts.Probe("cone", "N22", u=0.9)}
    direct = state.linearize(probes, wrt="load.0.scale")
    assert direct.method == "direct"
    adjoint = state.linearize(probes, wrt="load.0.scale", method="adjoint")
    assert adjoint.method == "adjoint"
    assert adjoint.residual < 1e-7
    np.testing.assert_allclose(adjoint.jacobian, direct.jacobian, rtol=1e-8)
    h = 1e-4
    minus, plus = solve(1 - h), solve(1 + h)
    expected = [(p(plus) - p(minus)) / (2 * h) for p in probes.values()]
    np.testing.assert_allclose(adjoint.jacobian[:, 0], expected, rtol=2e-5)
