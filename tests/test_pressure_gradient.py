"""Independent pressure integrals, reaction balance, work reciprocity and branches."""

import json
from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts
from tensyl import study
from tensyl.shells.element.kinematics import volume_moments


def test_eccentric_face_of_a_moving_bulged_cylinder_by_disks():
    # Move one cut, stretch and bulge a straight tube, keeping both normals
    # radial at the closure disks. Integrate the offset profile directly.
    radius, length, offset = 0.9, 2.3, -0.013
    shift, scale = 0.02, 1.003
    t, w = np.polynomial.legendre.leggauss(48)
    x = (1 + t) * length / 2
    weight = w * length / 2
    k = 2 * np.pi / length
    h = 0.035
    r = radius + h * (1 - np.cos(k * x))
    dr = h * k * np.sin(k * x)
    ddr = h * k * k * np.cos(k * x)
    field = np.zeros((len(t), 6, 3))
    field[:, 0, 0] = shift + (scale - 1) * x
    field[:, 1, 0] = scale - 1
    field[:, 0, 1] = r - radius
    field[:, 1, 1] = dr
    field[:, 2, 1] = ddr
    ref = np.array([radius, 1.0, 0.0, 0.0, offset])
    _, dv, dm = volume_moments(field, ref, x=x)
    norm = np.hypot(scale, dr)
    position = shift + scale * x - offset * dr / norm
    area = np.pi * (r + offset * scale / norm) ** 2
    projected = area * (scale - offset * scale**2 * ddr / norm**3)
    original = np.pi * (radius + offset) ** 2
    for change, expected in [(dv, projected - original), (dm, position * projected - x * original)]:
        assert 2 * np.pi * radius * (weight @ change) == pytest.approx(weight @ expected, abs=2e-14)


def tube():
    pytest.importorskip("numba")
    skin = ts.prepare(ts.Skin(thickness=0.004, material=ts.IsotropicMaterial(70e9, 0.3)))
    shell = ts.Shell(surface=ts.Cylinder(1, 3), section=skin, elements=16)
    return ts.Assembly({"tube": shell}, pressure_offset=-0.002).prepare(
        start=ts.Edge.clamped(), end=ts.Edge(radial=True, circumferential=True, rotation=True)
    )


LOAD = ts.Case(name="filled", pressure=150000, pressure_gradient=-18000, caps=True)


def test_first_moment_reciprocity_and_net_reaction():
    model = tube()
    reference = np.pi * 0.998**2 * 3
    linear = model.solve(LOAD, geometry="linear")
    assert linear.reactions[0, 0] == pytest.approx(18000 * reference, rel=1e-11)
    np.testing.assert_allclose(linear.at("tube", u=[0, 0.5, 1]).pressure, [150000, 123000, 96000])
    # Maxwell reciprocity of the two independent pressure coordinates.
    one = model.solve(replace(LOAD, pressure_gradient=0), geometry="linear")
    two = model.solve(replace(LOAD, pressure=0), geometry="linear")
    assert one.first_moment_change() * LOAD.pressure_gradient == pytest.approx(
        two.volume_change() * LOAD.pressure, rel=1e-10
    )
    s = model.solve(LOAD)
    assert s.reactions[0, 0] == pytest.approx(18000 * (reference + s.volume_change()), rel=1e-9)
    end = s.at("tube", u=1)
    assert end.pressure == pytest.approx(96000 - 18000 * end.axial, rel=1e-12)
    assert s.sample("tube")[-1, -1, 0].pressure == end.pressure
    probe = ts.Probe("tube", "N22", u=0.4)
    g = s.linearize({"hoop": probe}, wrt="pressure_gradient")

    def value(d):
        return probe(model.solve(replace(LOAD, pressure_gradient=-18000 + d)))

    assert g.gradient("hoop")["pressure_gradient"] == pytest.approx(
        (value(10) - value(-10)) / 20, rel=1e-7
    )
    # A mixed batch exercises the same gradient in the modal polynomial.
    skin = model.assembly.parts["tube"].section.wall
    trade = model.designs({"tube": ts.SkinSweep(skin, thickness=[0.004])})
    other = ts.Case(name="suction", caps=True, pressure_gradient=-25000)
    out = trade.solve(
        [LOAD, other, replace(LOAD, name="uniform", pressure_gradient=0)],
        probes={"hoop": probe},
        orders=range(18),
    )
    assert out["hoop"][0] == pytest.approx(probe(s), rel=1e-11)
    loss = model.solve(other).stability(orders=range(18))
    assert loss.nonpositive and out["nonpositive_orders"][1].to_list() == list(loss.nonpositive)


def test_pressure_support_and_loaded_cavity_contract():
    pytest.importorskip("numba")
    b = study.prepare(study.parse(study.example("tank")))
    with pytest.raises(ValueError, match="explicit axial"):
        b.base.solve(replace(LOAD, caps=False))
    with pytest.raises(ValueError, match="caps"):
        tube().solve(replace(LOAD, pressure=0, caps=False))
    with pytest.raises(ValueError, match="pressure_gradient"):
        replace(LOAD, pressure_gradient=np.inf)


def test_tank_support_volume_and_critical_tangent(tmp_path):
    pytest.importorskip("numba")
    b = study.prepare(study.parse(study.example("hydrostatic")))
    run = study.run(b)
    s = run.objects["service"]
    load = s.case
    job = run.report["jobs"]["service"]
    r = 1.5 - 0.0015
    initial = np.pi * r * r * (4 + 4 * r / 3)
    force = load.pressure_gradient * (initial + s.volume_change())
    assert job["pressure_force"] == pytest.approx(force, rel=3e-12)
    assert job["support_reactions"][0]["axial"] == pytest.approx(-force, rel=1.0e-9)
    assert job["first_moment_change"] == s.first_moment_change()
    aft = s.at("aft", u=0)
    assert aft.pressure == pytest.approx(load.pressure_at(aft.axial + 0.0015), rel=1e-13)
    text = run.write_html(tmp_path / "test.html").read_text()
    page = json.loads(text.split('id="data">', 1)[1].split("</script>", 1)[0])
    assert "pressure" in page["views"][0]["parts"][1]["values"]
    scan = run.objects["outside"]
    assert scan.order == 6
    key = "preload.pressure_gradient"
    change = scan.linearize(wrt=key)

    def crossing(d):
        limit = b.base.buckling(
            b.cases["outside"],
            preload=replace(load, pressure_gradient=load.pressure_gradient + d),
            orders=range(81),
            tolerance=1e-9,
            rtol=1e-6,
        )
        assert limit.order == scan.order
        (mode,) = limit.modes
        return limit.lower + (limit.upper - limit.lower) * mode.lower_work / (
            mode.lower_work - mode.upper_work
        )

    # The upper mode vector has finite error at the default bracket width.
    assert change.gradient[key] == pytest.approx((crossing(10) - crossing(-10)) / 20, rel=0.001)


def test_coupled_lobing_and_gradient_only_trace():
    base = tube()
    model = replace(base.assembly, pressure_offset=0).prepare(
        start=ts.Edge.clamped(), end=ts.Edge()
    )
    gradient = replace(LOAD, pressure=0)
    load = ts.RingLoad(at="end", order=2, cosine=(0, 200, 0), sine=(0, 95, 0))
    coupled = model.fourier(orders=(0, 2, 4))
    solution = coupled.solve(LOAD, loads=[load])
    assert solution.reactions[0, 0, 0] == pytest.approx(
        18000 * (3 * np.pi + solution.volume_change()), rel=1e-7
    )
    section = solution.at("tube", u=0.69, theta=[0, 0.4])
    np.testing.assert_allclose(
        section.pressure, LOAD.pressure_at(section.x + section.axial), rtol=1e-13
    )
    assert np.ptp(section.pressure) > 0
    np.testing.assert_allclose(
        solution.sample("tube").pressure[-1, -1, 0],
        solution.at("tube", u=1, theta=0).pressure,
        rtol=1e-12,
    )
    # An axisymmetric loading in a wider retained space must agree with
    # the one-block operator including the same pressure follower terms.
    s = model.solve(LOAD)
    wide = coupled.solve(LOAD, solver="krylov")
    assert wide.first_moment_change() == pytest.approx(s.first_moment_change(), rel=1e-8)
    for solver in (model, coupled):
        point = solver.trace(gradient, steps=2, step=0.03).points[-1]
        assert point.factor > 0
        state = point.solution()
        expected = model.solve(
            replace(gradient, pressure_gradient=gradient.pressure_gradient * point.factor)
        )
        assert state.volume_change() == pytest.approx(expected.volume_change(), rel=1e-7)
