"""Independent closed-surface resultants and moving wet-boundary checks."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")


def tank():
    section = ts.prepare(
        ts.Skin(thickness=0.01, material=ts.IsotropicMaterial(E=70e9, nu=0.3, density=2700))
    )

    def shell(profile):
        return ts.Shell(surface=profile, section=section, elements=5)

    head = shell(ts.EllipsoidalHead(radius=1.0, depth=0.5, end="start"))
    barrel = shell(ts.Cylinder(1.0, 2.0))
    return ts.Assembly(
        {
            "aft": head,
            "first": barrel,
            "dome": head,
            "second": barrel,
            "top": shell(ts.EllipsoidalHead(radius=1.0, depth=0.5, end="end")),
        },
        rings={
            "base": ts.Ring("aft.end", "first.start"),
            "common": ts.Ring("first.end", "dome.end", "second.start"),
            "upper": ts.Ring("second.end", "top.start"),
        },
        cavities={"a": ts.Cavity("first", "aft", "dome"), "b": ts.Cavity("second", "dome", "top")},
    )


def test_two_faces_and_gradients():
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    equal = m.solve(ts.Case(name="equal", cavities=dict(a=1e5, b=1e5)))
    assert equal.at("dome", u=0.2).pressure == 0.0
    case = ts.Case(
        name="head",
        cavities=dict(
            a=ts.Pressure(pressure=2e5, gradient=-12000), b=ts.Pressure(pressure=1e5, head=2000)
        ),
        ambient_pressure=8e4,
    )
    state = m.solve(case)
    wall = state.at("dome", u=0.5)
    expected = -98000 + 12000 * (wall.x + wall.axial)
    assert wall.pressure == pytest.approx(expected, rel=1e-12)
    vol = m.boundary.volume("a", state.evaluation.mapping.raw)
    assert state.connection("base").reaction[0, 0] * 2 * np.pi == pytest.approx(
        12000 * vol, rel=1e-8
    )
    assert state.sample("first").pressure[0, 0, 0] == pytest.approx(114000.0)


@pytest.mark.parametrize("a", [9.81, -9.81, 0.0])
def test_inventory_and_dry_inertia(a):
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    fuel = ts.Fill(fraction=0.5, density=900.0, ullage_pressure=150000.0)
    case = ts.Case(name="wet", acceleration=a, cavities={"a": fuel})
    s = m.solve(case)
    assert s.liquids["a"].volume == pytest.approx(np.pi, rel=1e-10)
    expected = 900 * np.pi * a
    assert 2 * np.pi * s.connection("base").reaction[0, 0] == pytest.approx(
        expected, rel=1e-8, abs=1.0e-5
    )
    dry = m.solve(replace(case, dry_inertia=True, masses={"upper": 50.0}))
    mass = m.assembly.mass
    assert mass is not None
    assert 2 * np.pi * dry.connection("base").reaction[0, 0] == pytest.approx(
        expected + (mass + 50) * a, rel=1e-8, abs=1e-5
    )
    if a:
        fixed = m.solve(replace(case, fill_control="fixed_level"))
        assert fixed.liquids["a"].level == pytest.approx(7 / 6, rel=1e-10)
        assert abs(fixed.liquids["a"].volume - np.pi) > 1.0e-6
    else:
        assert s.liquids["a"].level is None


def test_force_derivative_with_moving_liquid_surface():
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    case = ts.Case(
        name="wet",
        acceleration=10.0,
        cavities={"a": ts.Fill(volume=2.0, density=800.0, ullage_pressure=1.0e5)},
    )
    state = m.solve(case)
    from tensyl.shells._pressure import PressureWork

    work = state.evaluation.work
    T, _ = m.coordinates.restriction([0])
    v = state.evaluation.mapping.derivative() @ T @ np.random.default_rng(2).normal(size=T.shape[1])

    def force(t):
        raw = work.raw + t * v[:, None]
        return PressureWork(m.boundary, case, raw, m.boundary.prepare(case)[1]).force.ravel()

    approx = (force(1.0e-6) - force(-1.0e-6)) / (2.0e-6)
    exact = work.derivative() @ v
    assert np.linalg.norm(exact - approx) < 1e-6 * np.linalg.norm(exact)


def test_explicit_cap_thrust_and_profile():
    barrel = tank().isolate("first")
    m = barrel.prepare(
        supports={"base": ts.Edge(axial=True, circumferential=True), "common": ts.Edge()}
    )
    case = ts.Case(name="open", walls={"first": 1000})
    with pytest.raises(ValueError, match="ends"):
        m.solve(case)
    for v in ("closed", "wall_only"):
        s = m.refine(4).solve(replace(case, ends=dict(base=v, common=v)), geometry="linear")
        thrust = 500 if v == "closed" else 0
        np.testing.assert_allclose(
            s.evaluation.work.force[::6, 0][[0, -1]], [-thrust, thrust], atol=1e-10
        )
        x = s.at("first", u=0.5)
        assert x.membrane_force[0] == pytest.approx(500.0 if v == "closed" else 0.0, abs=1e-6)
    with pytest.raises(ValueError, match="full tank"):
        ts.Fill(fraction=1, density=1.0, ullage_pressure=0.0)
    profile = ts.Profile(stations=(0.0, 1.0, 2.0), values=(1000.0, 2000.0))
    s = m.solve(replace(case, ends=dict(base="closed", common="closed"), walls={"first": profile}))
    np.testing.assert_allclose(s.at("first", u=[0.25, 0.5, 0.75]).pressure, [1000, 2000, 2000])
