"""Cross-check the same physical drawing through both meridian topologies."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")


def barrel():
    material = ts.IsotropicMaterial(70e9, 0.25, density=2700)

    def sheet(t):
        return ts.Wall(ts.Sheet(t, material))

    return ts.Shell(
        surface=ts.Cylinder(1.0, 2.0),
        wall=sheet(0.01),
        elements=4,
        regions=(
            ts.Pattern(count=3, span=0.2, angle=0.1).region("splice", sheet(0.02)),
            ts.Pattern(count=3, span=0.1, angle=0.5).region(
                "doubler", sheet(0.03), start=0.15, end=0.65
            ),
        ),
    )


def models():
    shell = barrel()
    start, end = ts.Edge.clamped(), ts.Edge(radial=True, rotation=True, circumferential=True)
    chain = ts.Assembly({"wall": shell}).prepare(start=start, end=end)
    graph = ts.Assembly({"wall": shell}, rings={}).prepare(
        supports={"wall.start": start, "wall.end": end}
    )
    return chain, graph


def test_shared_wall_projection_and_named_recovery():
    chain, graph = models()
    orders = (0, 3, 6)
    a = chain.fourier(orders=orders).solve(
        ts.Case(name="pull", axial_force=1e5, caps=True), geometry="linear"
    )
    case = ts.Case(
        name="pull", walls={"wall": 0.0}, ends={"wall.start": "closed", "wall.end": "closed"}
    )
    b = graph.fourier(orders).solve(
        case, loads=[ts.Action("wall.end", axial=1e5)], geometry="linear"
    )
    for name, angle in [("acreage", 1.0), ("splice", 0.1), ("doubler", 0.5)]:
        sa, sb = (s.at("wall", u=0.45, theta=angle) for s in (a, b))
        assert sa.region == sb.region == name
        np.testing.assert_allclose(sa.displacement, sb.displacement, rtol=1e-8, atol=1e-13)
        np.testing.assert_allclose(sa.membrane_force, sb.membrane_force, rtol=1e-8, atol=1e-6)
    for s in (a, b):
        split = s.pickup("wall", u=0.45)
        assert set(split["region"]) == {"splice", "doubler"}
        assert (split["land_force"] + split["acreage_force"]).sum() == pytest.approx(1e5, rel=0.03)
        assert set(s.strength()["region"]) == {"acreage", "splice", "doubler"}
        assert sum(t.participation for t in s.resolution()) == pytest.approx(1.0)
        for row in s.strength().filter(quantity="N11").iter_rows(named=True):
            value = s.at(
                "wall", u=row["u"], theta=row["theta"], side=row["side"], region=row["region"]
            )
            assert value.membrane_force[0] == pytest.approx(row["value"], rel=1e-9)


def test_inertia_contains_the_truncated_doubler_and_its_phase():
    _, graph = models()
    m = graph.fourier((0, 3, 6))
    s = m.solve(ts.Case(name="inertia", acceleration=-4, dry_inertia=True), geometry="linear")
    forces = s.evaluation.work.force[::6].sum(axis=0) * 2 * np.pi
    extra = 4 * 2700 * np.array([0.01 * 2 * 3 * 0.2, 0.02 * 1 * 3 * 0.1])
    assert forces[0] == pytest.approx(4 * 2700 * 0.01 * 4 * np.pi + extra.sum())
    # Integral of cos(3 theta) over each group of arcs.
    assert forces[1] == pytest.approx(
        extra @ (np.cos([0.3, 1.5]) * np.sinc(np.array([0.3, 0.15]) / np.pi))
    )


def test_patterned_wet_stage_roundtrip_and_reaction():
    from tensyl import study

    bound = study.prepare(study.parse(study.example("patterned")))
    copy = study.capture(
        bound.model,
        id="replay",
        units="SI",
        cases=bound.cases.values(),
        loads=bound.loads,
        probes=bound.probes,
        jobs={k: v.model_dump() for k, v in bound.study.jobs.items()},
    )
    run = study.run(study.parse(copy.yaml()))
    s = run.objects["service"]
    assert s.residual < 1e-9
    assert len(s.connection("mount").pads()) == 4
    for ring in ("mount", "common", "top"):
        np.testing.assert_allclose(s.connection(ring).balance(), 0, atol=1e-6)
    top = s.model.layout.rings["top"]
    assert top.radius == pytest.approx(1.0)
    assert s.model.assembly.parts["lower"].regions[0].name == "weld"
    p = s.pressure("dome", u=0.6)
    assert p["total"] == pytest.approx(p["faces"]["oxidizer"] - p["faces"]["fuel"], abs=1e-8)
    for key, fill in s.case.cavities.items():
        assert s.liquids[key].level == fill.level
        assert s.liquids[key].mass == pytest.approx(fill.density * s.liquids[key].volume, rel=1e-12)
    # Both cavities are closed so ullage pressure cancels. Add the
    # equipment, all dry stock, the two liquid inventories and the arc load.
    mass = s.model.assembly.mass + 150 + sum(v.mass for v in s.liquids.values())
    axial = s.connection("skirt.start").reaction[0, 0] * 2 * np.pi
    assert axial == pytest.approx(mass * 9.80665 + 1500, rel=1e-7)


@pytest.mark.parametrize("explicit", [False, True])
def test_moving_polynomials_differentiate_the_same_closed_cylinder(explicit):
    from tensyl.shells.system.compact import Fit

    base = models()[int(explicit)]
    model = base.fourier((0, 3, 6), enrichment=Fit(stock=4, panel=4, sharp=False))
    probe = ts.Probe("wall", "N11", theta=0.49, u=0.34, region="doubler")

    def solve(m):
        if explicit:
            load = ts.Case(
                "pull", walls={"wall": 0.0}, ends={"wall.start": "closed", "wall.end": "closed"}
            )
            return m.solve(load, loads=[ts.Action("wall.end", axial=2e5)], tolerance=1e-10)
        return m.solve(ts.Case("pull", axial_force=2e5, caps=True), tolerance=1e-10)

    state = solve(model)
    keys = ["wall.doubler.span", "wall.doubler.angle"]
    gradients = [
        state.linearize({"force": probe}, wrt=keys, method=method).gradient("force")
        for method in ("direct", "adjoint")
    ]
    for key in keys:
        x = model.dimensions[key]
        h = 1e-4 * x
        left, right = [probe(solve(model.resize({key: x + step}))) for step in (-h, h)]
        slope = (right - left) / (2 * h)
        assert slope == pytest.approx(-130865.24 if key.endswith("span") else 2832.075, rel=1e-5)
        for g in gradients:
            assert g[key] == pytest.approx(slope, rel=2e-4)
