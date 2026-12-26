"""Arc virtual work checked against integration in physical coordinates."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")


def test_narrow_pad_gram_and_applied_work():
    from scipy.special import roots_legendre

    p = ts.Pattern(count=4, width=0.0003, angle=1.1)
    n = (0, 1, 3, 4, 5, 16)
    radius = 2.7
    h = 0.00015 / radius
    x, w = roots_legendre(20)
    t = (1.1 + np.arange(4)[:, None] * np.pi / 2 + x * h).ravel()
    basis = np.column_stack([np.ones_like(t)] + [f(k * t) for k in n[1:] for f in (np.cos, np.sin)])
    mean = basis.T * np.tile(w, 4) / 8
    np.testing.assert_allclose(p.gram(radius, n), mean @ basis * (4 * h / np.pi), atol=2e-18)
    np.testing.assert_allclose(
        p.projection(radius, n, "total"), mean.sum(axis=1) / (2 * np.pi), atol=1e-15
    )
    with pytest.raises(ValueError, match="finite"):
        ts.Attachment(pattern=p)
    with pytest.raises(ValueError, match="separately"):
        ts.Action("a", axial=100, order=2, pattern=p)


def sleeve(angle):
    mat = ts.IsotropicMaterial(70e9, 0.25, density=2700)
    sec = ts.prepare(ts.Skin(thickness=0.02, material=mat))

    def tube(r):
        return ts.Shell(surface=ts.Cylinder(r, 1.5), section=sec, elements=3)

    pads = ts.Pattern(count=4, span=0.32, angle=angle)
    K = np.diag([5.0, 2.0, 3.0, 0.7]) * 1e8
    K[1, 0] = K[0, 1] = 0.5e8
    ring = ts.Ring(
        "a.end", "b.start", attachments={"b.start": ts.Attachment(pattern=pads, matrix=K)}
    )
    model = ts.Assembly({"a": tube(1.0), "b": tube(0.98)}, rings={"joint": ring}).prepare(
        supports={"a.start": ts.Edge.clamped(), "b.end": ts.Edge()}
    )
    return model, ts.Action("b.end", axial=1000, pattern=ts.Pattern(angle=angle + 0.16, span=0.3))


def test_offset_sleeve_free_gaps_full_matrix_and_one_loaded_arc():
    from dataclasses import replace

    for phase in (0.15, 0.83):
        m, a = sleeve(phase)
        model = m.fourier(range(6))
        s = model.solve(loads=[a], geometry="linear")
        line = replace(a, axial=1000 / (0.98 * 0.3), measure="per_length")
        np.testing.assert_allclose(model._actions([line]), model._actions([a]), atol=1e-12)
        joint = s.connection("joint")
        np.testing.assert_allclose(joint.balance(), 0, atol=2e-7)
        pads = joint.pads()
        assert pads.height == 4
        totals = joint.resultant().filter(end="b.start")
        for field in ("fx", "fy", "fz", "mx", "my", "mz"):
            assert pads[field].sum() == pytest.approx(totals[field][0], abs=1e-6)
        result = s.connection("b.end").resultant()
        assert result["fx"][0] == pytest.approx(-1000, abs=1e-6)
        assert result["mz"][0] == pytest.approx(
            980 * np.cos(phase + 0.16) * np.sinc(0.15 / np.pi), abs=1e-6
        )
        rows = joint.at(theta=[phase, phase + 0.5]).filter(end="b.start")
        assert rows["on_pad"].to_list() == [True, False]
        assert rows["traction_axial"][1] == 0
        assert rows["traction_axial"][0] == pytest.approx(
            5e8 * rows["slip_axial"][0] + 0.5e8 * rows["slip_radial"][0]
        )
        # Rotating the pads and their single load together changes
        # the coefficients but preserves both the pencil and its limit.
        limit = m.capability(replace(a, axial=-1e9), orders=range(5), method="linear")
        assert limit.status == "linear_estimate"
        assert "coupled_basis_edge" in limit.findings
        if phase == 0.15:
            reference = pads["axial"].to_numpy()
            prediction = limit.prediction
        else:
            np.testing.assert_allclose(pads["axial"], reference, atol=1e-6)
            assert limit.prediction == pytest.approx(prediction, rel=1e-8)


def test_arc_projection_is_recomputed_when_testing_omitted_orders():
    from dataclasses import replace

    m, a = sleeve(0.3)
    shell = replace(m.assembly.parts["a"], elements=4)
    base = ts.Assembly({"a": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    load = ts.RingLoad(at="end", pattern=a.pattern, cosine=(a.axial, 0, 0))
    state = base.fourier(orders=(0, 1)).solve(ts.Case(name="pad"), loads=[load], geometry="linear")
    assert state.equilibrium_error(orders=range(4)) > 0.1
    table = state.equilibrium_spectrum(orders=range(4))
    assert max(table["residual"][:2]) < 1e-8
    assert min(table["residual"][2:]) > 0.1


def test_study_keeps_pad_law_and_force_measure():
    from tensyl import study

    m, a = sleeve(0.15)
    case = ts.Case(name="load")
    spec = study.capture(
        m.fourier(range(4)),
        id="pads",
        units="SI",
        cases=[case],
        loads={"load": [a]},
        jobs={"test": {"kind": "service", "case": "load", "angles": [0.0, 1.0]}},
    )
    b = study.prepare(study.parse(spec.yaml()))
    assert b.loads["load"] == (a,)
    assert b.model.layout.rings["joint"].attachments["b.start"].pattern.count == 4
    run = study.run(b)
    assert len(run.objects["test"].connection("joint").pads()) == 4


def test_named_arcs_at_the_seam():
    from tensyl import study

    m, a = sleeve(0)

    def arc(angle, scale):
        return ts.Attachment(pattern=ts.Pattern(angle=angle, span=0.5), matrix=np.eye(4) * scale)

    laws = (("front", arc(0, 1e8)), ("aft", arc(np.pi, 2e8)))

    def model(laws):
        ring = ts.Ring("a.end", "b.start", attachments={"b.start": ts.Attachment(arcs=laws)})
        return (
            ts.Assembly(m.assembly.parts, rings={"joint": ring})
            .prepare(supports=m.supports)
            .fourier(range(4))
        )

    with pytest.raises(ValueError, match="Overlapping"):
        model((*laws, ("conflict", arc(-0.1, 2e8))))
    base = model(laws)
    state = base.solve(loads=[a], geometry="linear")
    joint = state.connection("joint")
    assert joint.pads()["arc"].to_list() == ["front", "aft"]
    assert joint.pads()["axial"].sum() == pytest.approx(1000, abs=1e-6)
    data = joint.at(theta=[0, 1, np.pi]).filter(end="b.start")
    np.testing.assert_allclose(
        data["traction_axial"], data["slip_axial"].to_numpy() * [1e8, 0, 2e8]
    )
    spec = study.capture(base, id="arcs", units="SI", cases=[ts.Case(name="test")])
    restored = study.prepare(study.parse(spec.yaml()))
    assert restored.model.layout.rings["joint"].attachments["b.start"].arcs == laws
