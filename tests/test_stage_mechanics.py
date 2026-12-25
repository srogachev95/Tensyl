"""Independent equilibrium, offset, Fourier phase and spring checks."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
pytest.importorskip("polars")


def tube(radius=1.0, elements=5):
    metal = ts.IsotropicMaterial(E=70e9, nu=0.0, density=2700)
    return ts.Shell(
        surface=ts.Cylinder(radius, 2.0),
        section=ts.prepare(ts.Skin(thickness=0.01, material=metal)),
        elements=elements,
    )


def test_three_branch_load_at_an_unsupported_ring():
    b = tube()
    stage = ts.Assembly(
        {"b": b, "s": b, "d": b}, rings={"tee": ts.Ring("b.end", "s.end", "d.start")}
    )
    # Matching axial stiffness from the identical restrained spans.
    held = ts.Edge.clamped()
    model = stage.prepare(supports={"b.start": held, "s.start": held, "d.end": ts.Edge()})
    for m in (model, model.refine()):
        state = m.solve(loads=[ts.Action("d.end", axial=3.0e4)])
        joint = state.connection("tee")
        np.testing.assert_allclose(joint.totals()["axial"], [-1.5e4, -1.5e4, 3.0e4], rtol=2e-8)
        np.testing.assert_allclose(joint.balance(), 0.0, atol=1.0e-5)
        assert state.strength().height > 0


def test_split_controlled_by_attachment_not_a_support_reaction():
    k = 1e7
    laws = {
        "b.end": ts.Attachment(axial=k / (2 * np.pi)),
        "s.end": ts.Attachment(axial=2 * k / (2 * np.pi)),
    }
    b = tube()
    stage = ts.Assembly(
        {"b": b, "s": b, "d": b},
        rings={"tee": ts.Ring("b.end", "s.end", "d.start", attachments=laws)},
    )
    held = ts.Edge.clamped()
    m = stage.prepare(supports={"b.start": held, "s.start": held, "d.end": ts.Edge()})
    state = m.solve(loads=[ts.Action("d.end", axial=3.0e5)], geometry="linear")
    joint = state.connection("tee")
    # Include the two elastic barrels in series with the attachments.
    K = 2 * np.pi * 0.01 * 70e9 / 2
    keff = 1 / (1 / np.array([k, 2 * k]) + 1 / K)
    expected = -3e5 * keff / keff.sum()
    np.testing.assert_allclose(joint.totals()["axial"][:2], expected, rtol=1e-10)
    np.testing.assert_allclose(
        joint.at(theta=0)["slip_axial"][:2], expected / np.array([k, 2 * k]), rtol=1e-10
    )


def test_moment_and_angular_line_loads():
    b = tube()
    model = (
        ts.Assembly({"tube": b}, rings={})
        .prepare(supports={"tube.start": ts.Edge.clamped(), "tube.end": ts.Edge()})
        .fourier([0, 1, 2])
    )
    s = model.solve(
        geometry="linear",
        loads=[
            ts.Action("tube.end", axial=400 * np.pi),
            ts.Action("tube.end", axial=600 * np.pi, order=2),
            ts.Action("tube.end", order=1, axial=700),
        ],
    )
    j = s.connection("tube.end")
    np.testing.assert_allclose(
        j.at(theta=[0, np.pi / 2, np.pi])["axial"],
        [-500 - 350 / np.pi, 100, -500 + 350 / np.pi],
        atol=1e-7,
    )
    np.testing.assert_allclose(j.balance(), 0.0, atol=1e-7)
    assert j.resultant()["mz"][0] == pytest.approx(350, abs=1e-6)
    assert s.strength().height > 0


def test_offset_work_is_rigid_rotation_invariant():
    import jax

    from tensyl.shells.system.junction import endpoint_motion

    angle = 0.4
    w = np.cos(angle)
    v = np.sin(angle)
    # Rotate about x, including the hoop shift and radial displacement at both radii.
    z = np.zeros(13)
    z[1:3] = [w - 1, v]
    with jax.enable_x64():
        result = endpoint_motion(z, np.array([1.0, -0.2, 1.0, 0.0]))
    np.testing.assert_allclose(result, [0.0, 0.0, 0.8 * (w - 1), 0.0, 0.8 * v, 0.0], atol=1e-13)
