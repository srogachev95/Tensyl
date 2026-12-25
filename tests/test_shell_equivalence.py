"""Run the same hardware through independent banded and sparse coordinates."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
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
    assert limit.status == "instability", limit.diagnostic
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
