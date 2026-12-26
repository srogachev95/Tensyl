"""Independent closed-surface resultants and fixed liquid levels."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")


def tank():
    section = ts.Wall(ts.Sheet(0.01, ts.IsotropicMaterial(E=70000000000.0, nu=0.3, density=2700)))

    def shell(profile):
        return ts.Shell(surface=profile, wall=section, elements=5)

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
def test_prescribed_level_and_dry_inertia(a):
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    fuel = ts.Fill(level=7 / 6, density=900.0, ullage_pressure=150000.0)
    case = ts.Case(name="wet", acceleration=a, cavities={"a": fuel})
    s = m.solve(case)
    # The undeformed plane encloses half the tank, independently
    # of which end is wet. Its station stays fixed as the tank expands.
    raw = np.zeros((m._mesh.size, 1))
    direction = -1 if a < 0 else 1
    assert m.boundary.volume("a", raw, 7 / 6, direction) == pytest.approx(np.pi, rel=1e-10)
    assert s.liquids["a"].level == 7 / 6
    assert abs(s.liquids["a"].volume - np.pi) > 1e-6
    for part in ["aft", "first", "dome"]:
        pt = s.at(part, u=0.2)
        head = 900 * max(0, a * (7 / 6 - pt.x - pt.axial))
        assert s.pressure(part, u=0.2)["faces"]["a"] == pytest.approx(150000 + head, rel=1e-12)
    expected = 900 * s.liquids["a"].volume * a
    assert 2 * np.pi * s.connection("base").reaction[0, 0] == pytest.approx(
        expected, rel=1e-8, abs=1.0e-5
    )
    dry = m.solve(replace(case, dry_inertia=True, masses={"upper": 50.0}))
    mass = m.assembly.mass
    assert mass is not None
    assert dry.liquids["a"].level == 7 / 6
    expected = 900 * dry.liquids["a"].volume * a
    assert 2 * np.pi * dry.connection("base").reaction[0, 0] == pytest.approx(
        expected + (mass + 50) * a, rel=1e-8, abs=1e-5
    )


@pytest.mark.parametrize("orders", [(0,), (0, 1, 3)])
@pytest.mark.parametrize("override", [False, True])
def test_force_derivative_at_fixed_liquid_level(override, orders):
    m = tank().prepare(supports={"base": ts.Edge.clamped()}).fourier(orders)
    case = ts.Case(
        name="wet",
        acceleration=10.0,
        cavities={"a": ts.Fill(level=1 / 6 + 2 / np.pi, density=800.0, ullage_pressure=1.0e5)},
    )
    if override:
        case = replace(case, walls={"aft": 3000.0})
    state = m.solve(case)
    if override:
        assert state.pressure("aft", u=0.25)["total"] == 3000.0
        assert state.pressure("aft", u=0.25)["faces"]["a"] > 1.0e5
    from tensyl.shells.system.pressure import PressureWork

    work = state.evaluation.work
    T, _ = m.coordinates.restriction(orders)
    v = state.evaluation.mapping.derivative() @ T @ np.random.default_rng(2).normal(size=T.shape[1])

    def force(t):
        raw = work.raw + t * v.reshape(work.raw.shape)
        return PressureWork(m.boundary, case, raw).force.ravel()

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
    with pytest.raises(ValueError, match="level"):
        ts.Fill(level=np.nan, density=1.0, ullage_pressure=0.0)
    profile = ts.Profile(stations=(0.0, 1.0, 2.0), values=(1000.0, 2000.0))
    s = m.solve(replace(case, ends=dict(base="closed", common="closed"), walls={"first": profile}))
    np.testing.assert_allclose(s.at("first", u=[0.25, 0.5, 0.75]).pressure, [1000, 2000, 2000])


def test_thrust_path_and_current_area():
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    test = ts.DeltaPressure(target="dome", through=-1e5, balance_at="common")
    run = m.capability(test, orders=range(3), steps=1)
    assert run.status == "tested_bound", run.diagnostic
    state = run.last_stable.state
    R = 1 + state.at("dome", u=1.0).radial
    assert state.connection("base").reaction[0, 0] == pytest.approx(0, abs=1e-5)
    j = state.connection("common")
    assert 2 * np.pi * j.applied[0, 0] == pytest.approx(-1e5 * np.pi * R**2, rel=1e-9)
    assert abs(j.relative["dome.end"][0, 0]) < 1e-10
    assert abs(state.at("dome", u=1.0).radial) > 1.0e-7
    with pytest.raises(ValueError, match="balancing rim"):
        m.fixture(replace(test, reaction="base"))
    T, _ = m.coordinates.restriction([0])
    v = T @ np.random.default_rng(0).normal(size=T.shape[1])

    def f(t):
        return m._evaluate(state.q + t * v[:, None], state.case, m._actions([])).residual

    approx = (f(1e-6) - f(-1e-6)) / 2e-6
    exact = state.evaluation.tangent @ v
    assert np.linalg.norm(approx - exact) < 1.0e-6 * np.linalg.norm(exact)


def test_cone_wall_axial_projection_and_end_reversal():
    shell = ts.Shell(
        surface=ts.ConicalFrustum(1.0, 0.7, 2.0), wall=tank().parts["first"].wall, elements=6
    )
    m = ts.Assembly({"cone": shell}, rings={}).prepare(
        supports={"cone.start": ts.Edge.clamped(), "cone.end": ts.Edge()}
    )
    fixture = ts.DeltaPressure(
        target="cone",
        through=1000,
        reaction="cone.start",
        ends={"cone.start": "wall_only", "cone.end": "wall_only"},
    )
    s = m.capability(fixture, orders=[0, 1], steps=1)
    force = np.pi * (1 - 0.7**2) * 1000
    assert s.fixture["thrust"] == pytest.approx(force)
    end = s.last_stable.state
    R = 0.7 + end.at("cone", u=1.0).radial
    assert -end.connection("cone.start").reaction[0, 0] * 2 * np.pi == pytest.approx(
        np.pi * (1 - R**2) * 1000, rel=1e-8
    )
    sealed = replace(fixture, ends={"cone.start": "closed", "cone.end": "closed"})
    test = m.capability(sealed, orders=[0, 1], steps=1)
    assert test.fixture["thrust"] == 0
    last = test.last_stable.state
    assert last.evaluation.work.thrust["cone.start"] == pytest.approx(-np.pi * 1000)
    assert last.evaluation.work.thrust["cone.end"] > 0
    assert abs(last.connection("cone.start").reaction[0, 0]) < 1e-6


def test_closed_head_and_inventory_failures():
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    with pytest.raises(ValueError, match="exposed"):
        m.fixture(
            ts.DeltaPressure(
                target="dome", through=-1.0e4, reaction="base", ends={"common": "closed"}
            )
        )
    with pytest.raises(ValueError, match="mass"):
        m.solve(
            ts.Case(name="equipment", dry_inertia=True, acceleration=10.0, masses={"absent": 1.0})
        )
    missing = ts.Wall(ts.Sheet(0.01, ts.IsotropicMaterial(70000000000.0, 0.3)))
    with pytest.raises(ValueError, match="first"):
        m.with_walls({"first": missing}).solve(
            ts.Case(name="dry", dry_inertia=True, acceleration=10.0)
        )
    case = ts.Case(
        name="too much", cavities={"a": ts.Fill(level=10.0, density=900.0, ullage_pressure=1.0e5)}
    )
    bad = m.capability(ts.Action("upper", axial=-100), preload=case, orders=[0])
    assert bad.status == "invalid_inventory" and bad.critical is None and bad.bound is None
    empty = ts.Case(
        name="gas",
        acceleration=9.8,
        cavities={"a": ts.Pressure(pressure=2.0e5)},
    )
    solution = m.solve(empty)
    assert "a" not in solution.liquids
    assert solution.at("aft", u=0.2).pressure == pytest.approx(2.0e5)


def test_fixed_plane_at_an_element_boundary():
    from tensyl.shells.system.pressure import PressureWork

    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    # The aft head holds pi/3. The next 0.8 m ends precisely at a node.
    case = ts.Case(
        name="node",
        acceleration=10.0,
        cavities={"a": ts.Fill(level=1.3, density=820.0, ullage_pressure=0.0)},
    )
    q = np.zeros((m._mesh.size, 1))
    work = PressureWork(m.boundary, case, q)
    assert work.liquids["a"].level == pytest.approx(1.3, abs=1e-10)
    T, _ = m.coordinates.restriction([0])
    d = (
        m.coordinates.map(np.zeros((m.coordinates.size, 1)), m.phi).derivative()
        @ T
        @ np.random.default_rng(7).normal(size=T.shape[1])
    )
    analytic = work.derivative() @ d
    for h in [1.0e-7, -1.0e-7]:
        y = PressureWork(m.boundary, case, q + h * d[:, None])
        slope = (y.force - work.force).ravel() / h
        assert np.linalg.norm(slope - analytic) / np.linalg.norm(analytic) < 1e-5


def test_fixed_level_pressure_work_on_a_common_dome_with_local_polynomials():
    from tensyl.shells.system.compact import Fit
    from tensyl.shells.system.pressure import PressureWork

    drawing = tank()
    shell = drawing.parts["first"]
    stock = ts.Wall(ts.Sheet(0.013, shell.wall.layers[0].material))
    strip = ts.Pattern(span=0.15, angle=0.42).region("land", stock)
    parts = {**drawing.parts, "first": replace(shell, regions=(strip,))}
    base = replace(drawing, parts=parts).prepare(supports={"base": ts.Edge.clamped()})
    fit = Fit(stock=4, panel=4, sharp=False)
    model = base.fourier((0, 1, 2), enrichment=fit)
    assert model.width == 14 and len(model.space.intervals) == 3
    with pytest.raises(ValueError, match="continuous local polynomials"):
        base.fourier((0, 1, 2), enrichment=Fit())
    # The atmospheric reference and both pressure faces are distinct.
    # Raising cavity b above a should reverse the signed dome pressure.
    fuel = ts.Fill(level=7 / 6, density=900, ullage_pressure=150000)
    for bias in (-5000.0, 5000.0):
        case = ts.Case(name="wet", acceleration=9.81, cavities={"a": fuel, "b": 150000 + bias})
        state = model.solve(case)
        liquid = state.liquids["a"]
        assert liquid.level == fuel.level
        assert 2 * np.pi * state.connection("base").reaction[0, 0] == pytest.approx(
            fuel.density * liquid.volume * case.acceleration, rel=1e-7
        )
        p = state.pressure("dome", u=0.4, theta=0.4)
        assert p["total"] == pytest.approx(bias)
        assert p["faces"]["b"] - p["faces"]["a"] == pytest.approx(bias)

    work = state.evaluation.work
    T, _ = model.coordinates.restriction(model.space.constraints)
    assert T.shape[0] == model.coordinates.size * model.width
    v = (
        state.evaluation.mapping.derivative()
        @ T
        @ np.random.default_rng(42).normal(size=T.shape[1])
    )
    assert np.linalg.norm(v.reshape(-1, model.width)[:, -1]) > 0

    def force(h):
        return PressureWork(
            model.boundary, case, work.raw + h * v.reshape(work.raw.shape)
        ).force.ravel()

    exact = work.derivative() @ v
    for h in (1e-6, 1e-7):
        central = (force(h) - force(-h)) / (2 * h)
        assert np.linalg.norm(central - exact) < 1e-6 * np.linalg.norm(exact)
