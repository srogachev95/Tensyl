"""Cross-check the same physical drawing through both meridian topologies."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")


def barrel():
    material = ts.IsotropicMaterial(70e9, 0.25, density=2700)

    def sheet(t):
        return ts.prepare(ts.Skin(thickness=t, material=material))

    return ts.Shell(
        surface=ts.Cylinder(1.0, 2.0),
        section=sheet(0.01),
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
