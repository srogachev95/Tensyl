"""Run the same hardware through independent banded and sparse coordinates."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tests.test_tank import tank as tank


def compare(left, right):
    for key in ("membrane_force", "moment"):
        np.testing.assert_allclose(getattr(left, key), getattr(right, key), rtol=2e-6, atol=2e-5)


@pytest.mark.parametrize("factor", range(1, 5))
def test_free_readme_vessel(tank, factor):
    chain = tank["tank"]
    if factor > 1:
        chain = chain.refine(factor)
    parts = chain.assembly.parts
    drawing = ts.Assembly(
        parts,
        rings={
            "base": ts.Ring("aft.end", "barrel.start"),
            "top": ts.Ring("barrel.end", "forward.start"),
        },
        cavities={"tank": ts.Cavity(*parts)},
    )
    graph = drawing.prepare(supports={})
    orders = range(9)
    for p in (0.0, 1000.0, 80000.0, -30000.0, -46000.0):
        a = chain.solve(ts.Case(name="service", pressure=p))
        b = graph.solve(ts.Case(name="service", cavities={"tank": p}))
        assert b.residual < 1e-9
        unstable = a.stability(orders=orders).nonpositive
        assert b.stability(orders=orders).positive == tuple(i not in unstable for i in orders)
        for name in parts:
            stations = np.array([0.1, 0.5, 0.9])
            compare(a.at(name, u=stations), b.at(name, u=stations))
        for name in ("base", "top"):
            np.testing.assert_allclose(b.connection(name).balance(), 0, atol=0.003)
    clamped = drawing.prepare(supports={"base": ts.Edge.clamped()})
    assert clamped.solve(ts.Case(name="held", cavities={"tank": 80000})).residual < 1e-9
    test = ts.DeltaPressure(target=tuple(parts), through=-80000)
    assert graph.fixture(test)["thrust"] == 0
    limit = graph.capability(test, orders=orders, steps=4)
    reference = chain.buckling(tank["vacuum"], orders=orders, tolerance=1e-8, rtol=1e-5)
    assert limit.status is ts.Status.INSTABILITY, limit.diagnostic
    assert all(isinstance(row, ts.Evidence) for row in limit.history)
    assert limit.modes[0].order == reference.order == 5
    assert limit.critical == pytest.approx(-44308.15, abs=0.2)
    assert limit.critical == pytest.approx(-80000 * reference.factor, rel=1e-5)


def barrel(factor=1, landed=False):
    metal = ts.IsotropicMaterial(70e9, 0.3, density=2700, alpha=23e-6)

    def skin(t):
        return ts.prepare(ts.Skin(thickness=t, material=metal))

    bands = (ts.Land(count=3, width=0.08, section=skin(0.013)),) if landed else ()
    return ts.Shell(
        surface=ts.Cylinder(1, 2), section=skin(0.01), elements=4 * factor, regions=bands
    )


@pytest.mark.parametrize("factor", range(1, 5))
@pytest.mark.parametrize("landed", [False, True])
def test_ring_actions_and_heat(factor, landed):
    parts = {"tube": barrel(factor, landed)}
    fixed, free = ts.Edge.clamped(), ts.Edge()
    orders = [0, 1, 3] if landed else [0, 1]
    a = ts.Assembly(parts).prepare(start=fixed, end=free).fourier(orders=orders)
    b = (
        ts.Assembly(parts, rings={})
        .prepare(supports={"tube.start": fixed, "tube.end": free})
        .fourier(orders)
    )
    moment, torque, axial = 700.0, 230.0, 3000.0
    left = a.solve(
        ts.Case(name="hot", axial_force=axial, delta_temperature=8),
        loads=[ts.BendingMoment(moment=moment), ts.Torque(torque=torque)],
    )
    right = b.solve(
        ts.Case(name="hot", delta_temperature=8),
        loads=[
            ts.Action("tube.end", axial=axial, circumferential=torque),
            ts.Action("tube.end", axial=2 * moment, order=1),
        ],
    )
    for angle in (0.0, 0.3, 1.4):
        compare(
            left.at("tube", u=[0.2, 0.7], theta=angle), right.at("tube", u=[0.2, 0.7], theta=angle)
        )
    # Compare actions conjugate to the same physical nodal slopes.
    # The ring rotation instead carries a moment scaled by the current stretch.
    # The chain applies the opposite axial action directly to its fixed end.
    reaction = left.reactions[0, [0, 2, 4, 3]].copy()
    reaction[0, 0] -= axial
    np.testing.assert_allclose(
        reaction,
        2 * np.pi * right.evaluation.raw[[0, 2, 4, 3]],
        rtol=1e-6,
        atol=1e-4,
    )


def test_computational_frame_cannot_react_a_dead_load():
    m = ts.Assembly({"tube": barrel()}, rings={}).prepare(
        supports={"tube.start": ts.Edge(), "tube.end": ts.Edge()}
    )
    with pytest.raises(ValueError, match="free rigid motion"):
        m.solve(loads=[ts.Action("tube.end", axial=100.0)])
    with pytest.raises(ValueError, match="free rigid motion"):
        m.solve(loads=[ts.Action("tube.end", circumferential=100.0)])
    state = m.solve(
        loads=[ts.Action("tube.end", axial=-100.0), ts.Action("tube.start", axial=100.0)]
    )
    with pytest.raises(ValueError, match="tilt restraint"):
        state.stability(orders=[0, 1])


def test_shared_ring_compilation_and_case_pressure(tank):
    base = tank["tank"]
    parts = base.assembly.parts
    drawing = ts.Assembly(
        parts,
        rings={
            "base": ts.Ring("aft.end", "barrel.start"),
            "top": ts.Ring("barrel.end", "forward.start"),
        },
        cavities={"fluid": ts.Cavity(*parts)},
    )
    graph = drawing.prepare()
    fast = drawing.prepare(shared_nodes=True)
    case = ts.Case("fill", pressure=80000)
    states = (
        base.solve(case),
        graph.solve(case),
        fast.solve(ts.Case("fill", cavities={"fluid": 80000})),
    )
    for state in states:
        assert type(state.model) is ts.Model
        assert type(state) is ts.Solution
        compare(state.at("barrel", u=0.42), states[0].at("barrel", u=0.42))
    assert fast.refine().ring_names == fast.ring_names
    assert fast.free_dofs == base.free_dofs
    assert fast.ring_names["base"] == ts.Joint("aft", "barrel")
    trial = ts.Case("vacuum", pressure=-80000)
    assert graph.solve().buckling(trial, orders=range(9), intervals=4).critical == pytest.approx(
        -80000 * fast.solve().buckling(trial, orders=range(9), intervals=4, tolerance=1e-8).factor,
        rel=1e-4,
    )
    with pytest.raises(ValueError, match="explicit cavity"):
        graph.solve(ts.Case("ambiguous", pressure=10, cavities={"fluid": 10}))


def test_named_loads_and_supports():
    parts = {"one": barrel(), "two": barrel()}
    chain = ts.Assembly(parts).prepare(supports={"start": ts.Edge.clamped(), "end": ts.Edge()})
    rings = {"one/two": ts.Ring("one.end", "two.start")}
    drawing = ts.Assembly(parts, rings=rings)
    supports = {"one.start": ts.Edge.clamped(), "two.end": ts.Edge()}
    graph = drawing.prepare(supports=supports)
    fast = drawing.prepare(supports=supports, shared_nodes=True)
    cases = [
        ts.Case("phase", loads=(ts.Action("one/two", axial=700, phase=0.8, order=1),)),
        ts.Case("moment", loads=(ts.BendingMoment(at="one/two", moment=350, angle=0.8),)),
        ts.Case("sine", loads=(ts.RingLoad(at="one/two", order=1, sine=(15, 0, 0)),)),
        ts.Case("torque", loads=(ts.Torque(at="one/two", torque=230),)),
    ]
    values = []
    for model in (chain, graph, fast):
        state = model.fourier([0, 1])
        assert type(state) is ts.Model
        rows = [state.solve(c).at("two", u=0.35, theta=0.25).displacement for c in cases]
        np.testing.assert_allclose(rows[0], rows[1], rtol=1e-7, atol=1e-12)
        values.append(rows)
    np.testing.assert_allclose(values[0], values[1], rtol=1e-6, atol=1e-12)
    np.testing.assert_allclose(values[0], values[2], rtol=1e-6, atol=1e-12)
    with pytest.raises(ValueError, match="once"):
        chain.solve(cases[0], loads=cases[0].loads)
    with pytest.raises(ValueError, match="without offsets"):
        ts.Assembly(parts, rings={"join": ts.Ring("one.end", "two.start", radius=1.1)}).prepare(
            supports=supports, shared_nodes=True
        )
