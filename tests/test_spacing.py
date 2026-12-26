"""Verify physical station identity, wavelength and sampling on nonuniform meshes."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")

EXAMPLE = Path(__file__).resolve().parents[1] / "docs/examples/scripts/sensitivity.py"
AL = ts.IsotropicMaterial(70e9, 0.3, density=2700)
SKIN = ts.Skin(thickness=0.005, material=AL)
PART = ts.Shell(surface=ts.Cylinder(2.0, 4.0), section=ts.prepare(SKIN), elements=64)


@pytest.mark.parametrize("choice", ["start", "end", "both", None])
def test_nested_intervals_and_physical_wave_derivatives(choice):
    from tensyl.shells.results.resolution import mode_resolution

    shell = replace(PART, cluster=choice)
    model = ts.Assembly({"b": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    u = shell.stations
    assert not u.flags.writeable
    dense = model.refine().assembly.parts["b"].stations
    np.testing.assert_allclose(dense[::2], u, rtol=0.0, atol=2e-15)
    assert np.min(np.diff(dense)) >= 1 / 128 / 32 - 1.0e-15
    m = model._mesh
    x = m.nodes[:, 0]
    np.testing.assert_allclose(x, 4 * u, rtol=1.0e-15)
    q = np.zeros((m.size, 1), complex)
    q[2::6, 0] = np.sin(np.pi * x)
    q[3::6, 0] = np.pi * np.cos(np.pi * x)
    (report,) = mode_resolution(m, [4], q, ts.ValidityThresholds())
    # The imposed field has two full sine waves in 4 m. A finer
    # mesh at one end must not rescale the physical wavelength.
    assert report.variation is not None
    assert report.variation[0] == pytest.approx(1.0, rel=3.0e-5)
    assert report.variation[1] == pytest.approx(2.0 / np.pi, rel=1.0e-10)


def test_curved_output_and_one_sided_queries_agree_at_graded_station():
    shell = replace(
        PART,
        surface=ts.EllipsoidalHead(radius=2.0, depth=1.0, end="start"),
        elements=12,
        cluster="end",
    )
    model = ts.Assembly(
        {"head": shell, "wall": replace(PART, cluster="start", elements=14)}
    ).prepare(end=ts.Edge.clamped())
    case = ts.Case(name="fill", pressure=20.0e3, caps=True)
    state = model.solve(case)
    field = state.sample("head", samples_per_element=4)
    u = shell.stations[7]
    assert field.u[6, -1, 0] == field.u[7, 0, 0] == u
    for side, k, j in (("left", 6, -1), ("right", 7, 0)):
        point = state.at("head", u=u, side=side)
        np.testing.assert_allclose(point.curvature, field.curvature[k, j, 0], rtol=1e-9, atol=1e-13)
    targets = {side: ts.Probe("head", "curvature11", u=u, side=side) for side in ("left", "right")}
    assert abs(targets["left"](state) - targets["right"](state)) > 1e-10
    table = model.designs({"head": ts.SkinSweep(SKIN, thickness=[0.005, 0.004])}).solve(
        case, probes=targets, orders=range(5), size=2
    )
    for key, probe in targets.items():
        assert table[key][0] == pytest.approx(probe(state), rel=1.0e-8)
    assert table["orders_positive"][0] == state.stability(orders=range(5)).positive_definite
    assert model.remesh(cluster={"head": None}).assembly.parts["head"].cluster is None
    with pytest.raises(ValueError, match="cluster"):
        model.remesh(cluster={"head": "abc"})  # ty: ignore[invalid-argument-type]
    with pytest.raises(ValueError, match="parts"):
        model.remesh(elements={"unknown": 12})


def test_clustering_resolves_a_boundary_gradient_with_fewer_elements():
    setup = runpy.run_path(str(EXAMPLE))
    m = setup["model"]
    joint = m.remesh(cluster={"base": "end", "tube": "start"})

    def gradient(model):
        state = model.solve(setup["case"])
        return state.linearize(
            {"tip": setup["targets"]["tip"]}, wrt="tube.total_height"
        ).jacobian.item()

    uniform = gradient(m)
    graded = gradient(joint)
    refined = gradient(joint.refine(2))
    reference = gradient(joint.refine(4))
    assert abs(graded / reference - 1) < 0.02
    assert abs(refined / reference - 1) < 0.002
    assert abs(uniform / reference - 1) > 1
    assert joint.assembly.mass == m.assembly.mass
