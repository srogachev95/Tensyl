"""Interior supports, generalized reactions and ring work under refinement."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")

MATERIAL = ts.IsotropicMaterial(E=70e9, nu=0.3, density=2700)
SECTION = ts.prepare(ts.Skin(thickness=0.006, material=MATERIAL))
HOLD = ts.Joint("aft", "barrel")
LOAD = ts.Joint("barrel", "front")


def drawing(*, closed=False):
    parts = {}
    for name, end in (("aft", "start"), ("barrel", None), ("front", "end")):
        surface = (
            ts.EllipsoidalHead(radius=1.2, depth=1.2, end=end)
            if closed and end
            else ts.Cylinder(1.2, 3.0 if not end else 1.0)
        )
        parts[name] = ts.Shell(surface=surface, section=SECTION, elements=8 if end else 12)
    return ts.Assembly(parts)


def test_joint_identity_survives_refinement_and_rejects_wrong_connections():
    tank = drawing(closed=True)
    assert tank.joints == (HOLD, LOAD)
    origin = tank.prepare(supports={HOLD: ts.Edge.clamped()})
    case = ts.Case(name="fill", pressure=3e4)
    for model in (origin, origin.refine(2)):
        s = model.solve(case)
        np.testing.assert_array_equal(s.at("barrel", u=0).displacement, 0.0)
        assert abs(s.support_reactions[HOLD].radial) > 1e3
        assert abs(s.support_reactions[HOLD].axial) < 1e-5  # pressure has zero net force
        assert s.stability(orders=range(5)).positive_definite
    for joint in (ts.Joint("aft", "front"), ts.Joint("barrel", "aft"), ts.Joint("part", "barrel")):
        with pytest.raises(ValueError, match="neighboring"):
            tank.prepare(supports={joint: ts.Edge()})
    with pytest.raises(TypeError, match="Joint"):
        tank.prepare(supports={"aft": ts.Edge()})
    with pytest.raises(ValueError, match="distinct"):
        ts.Joint("aft", "aft")


@pytest.mark.parametrize("closed", [False, True])
def test_ring_transfer_to_interior_support_includes_generalized_moment(closed):
    model = (
        drawing(closed=closed)
        .prepare(
            start=None if closed else ts.Edge(),
            end=None if closed else ts.Edge(),
            supports={HOLD: ts.Edge.clamped()},
        )
        .fourier(orders=range(3))
    )
    F, M, T = 20000.0, 75000.0, 2400.0
    loads = [
        ts.LateralForce(at=LOAD, force=F),
        ts.Torque(at=LOAD, torque=T),
        ts.BendingMoment(at=LOAD, moment=M),
    ]
    s = model.solve(ts.Case(name="line"), loads=loads, geometry="linear")
    support = s.support_reactions[HOLD]
    # Resolve the transverse force in a fixed Cartesian direction. The
    # cosine axial work and the normal slope work both contribute a couple.
    assert support.radial[1] - support.circumferential[2] == pytest.approx(-F, rel=2e-8)
    assert 1.2 * support.axial[1] - support.rotation[1] == pytest.approx(F * 3.0 - M, rel=2e-8)
    assert 1.2 * support.circumferential[0] == pytest.approx(-T, rel=2e-8)
    assert not support.axial.flags.writeable
    with pytest.raises(ValueError, match="restrained"):
        model.solve(ts.Case(name="blocked"), loads=[ts.Torque(at=HOLD, torque=T)])
    with pytest.raises(ValueError, match="neighboring"):
        model.solve(
            ts.Case(name="skipped"), loads=[ts.Torque(at=ts.Joint("aft", "front"), torque=T)]
        )


def test_ring_bending_with_planar_caps_and_wider_stability_space():
    base = drawing().prepare(start=ts.Edge.clamped(), end=ts.Edge())
    model = base.fourier(orders=range(3))
    case = ts.Case(name="fill", pressure=10000.0, caps=True)
    increment = ts.Case(name="bend", caps=True)
    loads = [ts.BendingMoment(at=LOAD, moment=3000.0)]
    state = model.solve(case, loads=loads)
    assert (
        abs(
            state.at("barrel", u=1.0, theta=0.0).axial
            - state.at("barrel", u=1.0, theta=np.pi).axial
        )
        > 1e-8
    )
    assert state.amplitude(1)[-1, 0] == 0.0
    trial = model.buckling(increment, preload=case, loads=loads, orders=range(4), intervals=2)
    assert trial.status == "no_loss_sampled"
    np.testing.assert_allclose(trial.lower_state.amplitude(1), state.amplitude(1), atol=2.0e-11)
