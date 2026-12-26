"""Angular compatibility, independent work checks and NASA Design 1."""

import json
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tensyl.shells.system.angular import Angular
from tests.test_accuracy import models
from tests.test_land_gauges import samples


def test_periodic_c1_motion_transfer_and_duality():
    x = Angular((0, 3, 6), 3, 9, (0.0, 0.04))
    y = x.extend(tuple(range(10)), 80, 1)
    np.testing.assert_allclose(y.project.T @ y.phi[:, 0], np.eye(y.width), atol=1e-9)
    a = np.random.default_rng(7).normal(size=(3, x.width))
    b = y.transfer(x, a)
    theta = np.linspace(-0.02, 0.06, 100)
    np.testing.assert_allclose(x.at(theta)[:, 0] @ a.T, y.at(theta)[:, 0] @ b.T, atol=2e-8)
    for cut in x.breaks:
        # Value and tangent are continuous even where the curvature jumps.
        left, right = x.at(np.array([cut - 1e-11, cut + 1e-11]))[:, :2] @ a.T
        np.testing.assert_allclose(left, right, rtol=2e-6, atol=1e-5)
    t = x.at(theta)
    np.testing.assert_allclose(x.at(theta + x.period)[:, :2], t[:, :2], atol=1e-8)
    assert not models()[0].fourier(orders=(0, 3), enrichment="auto").space.knots


def test_cyclic_basis_record_and_coincident_edge_owners():
    chain, _ = models(contrast=1.3)
    pattern = ts.Pattern(count=3, width=0.1)
    load = ts.RingLoad(pattern=pattern, cosine=(1.0, 0.0, 0.0))
    x = chain.fourier(orders=(0, 3, 6), loads=[load], enrichment="fixed").space
    assert len(x.knots) == 2
    assert [(r["kind"], r["owner"]) for r in x.owners[:2]] == [("wall", "b/seam")] * 2
    assert [r["kind"] for r in x.owners[2:]] == ["load"] * 2
    y = x.extend((0, 1, 2, 4, 5, 7, 8), 65, 1, phase=1)
    z = Angular.from_record(json.loads(json.dumps(y.record())))
    assert len(z.owners) == 12 and z.phase == 1
    np.testing.assert_array_equal(y.theta, z.theta)
    np.testing.assert_allclose(y.phi, z.phi, rtol=2e-12, atol=2e-12)


def test_graph_and_chain_share_an_enriched_shell():
    a, b = models(contrast=1.5)
    opts = dict(orders=(0, 3, 6), enrichment="fixed")
    q = a.fourier(**opts).solve(ts.Case(name="pull", axial_force=1000))
    p = b.fourier(**opts).solve(loads=[ts.Action("b.end", axial=1000)])
    assert len(q.model.space.knots) == len(p.model.space.knots) == 2
    assert p.model.repeats == q.model.repeats == 3
    for theta in (0.01, 0.2, 0.9):
        v, w = (s.at("b", u=0.5, theta=theta) for s in (p, q))
        np.testing.assert_allclose(v.strain, w.strain, rtol=2e-5, atol=2e-13)
        np.testing.assert_allclose(v.displacement, w.displacement, rtol=1e-6, atol=1e-14)
    np.testing.assert_allclose(p.connection("b.start").balance(), 0, atol=1e-5)


def test_physical_strip_integrals_on_cut_frustum_elements():
    from dataclasses import replace

    base, _ = models(contrast=1.5)
    shell = base.assembly.parts["b"]
    strip = replace(shell.regions[0], start=0.17, end=0.79, angle=0.003)
    cone = replace(shell, surface=ts.ConicalFrustum(1.0, 1.4, 2.0), regions=(strip,))
    model = ts.Assembly({"b": cone}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    fixed = model.fourier(orders=(0, 3, 6), enrichment="fixed")
    assert len(fixed.space.knots) == 6
    (data,) = fixed._projection.strips
    # The actual developed width stays fixed as the radius grows. Check
    # area and a complex Fourier moment against analytic integrals, including
    # the edge wrapping through zero and the two partial meridian elements.
    length = np.hypot(2.0, 0.4) * (strip.end - strip.start)
    assert data.weights.sum() * 2 * np.pi == pytest.approx(length * 0.1 * 3, rel=2e-12)
    half = 0.05 / data.reference[..., 0]
    expected = np.exp(6j * strip.angle) * np.sinc(6 * half / np.pi)
    wave = data.phi[..., 0, 3] + 1j * data.phi[..., 0, 4]
    measured = np.sum(data.weights * wave, axis=-1) / data.weights.sum(axis=-1)
    np.testing.assert_allclose(measured, expected, rtol=2e-12)


def test_enriched_action_matches_tangent_and_finite_difference():
    chain, _ = models(contrast=1.5)
    model = chain.fourier(orders=(0, 3, 6), enrichment="fixed")
    m = chain._mesh
    args = chain._args(ts.Case(name="load", pressure=2e3, caps=True), 1.0)
    p = model._projection
    rng = np.random.default_rng(6)
    q, d = rng.normal(size=(2, len(m.indices), 12 * model.width)) * 1.0e-7
    tangent = p.derivatives(q, args, 0.0)[1]
    action = p.product(q, d, args, 0.0)
    np.testing.assert_allclose(np.einsum("eij,ej->ei", tangent, d), action, rtol=2e-8, atol=0.001)
    h = 0.001
    fd = (p.residual(q + h * d, args, 0.0) - p.residual(q - h * d, args, 0.0)) / (2 * h)
    assert np.linalg.norm(action - fd) < 2e-7 * np.linalg.norm(action)


def test_cyclic_breaks_symmetry_and_agrees_with_full_circle(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    from importlib import import_module

    w = import_module("weld_lands")

    m = w.drawing("inward", elements=6, order=6)
    model = m.base.fourier(orders=m.orders, enrichment="fixed")
    a = model.solve(w.INCREMENT)
    c = a.cyclic_stability(orders=range(7))
    d = a.stability(orders=range(7))
    assert set(c.modes) == set(range(4))
    assert c.family == 3
    assert c.governing.ratio == pytest.approx(d.ratio, rel=2e-7)
    assert d.edge_fraction + sum(d.energy_fractions) == pytest.approx(1.0)


@pytest.mark.parametrize("gauge", [0.2, 0.4])
def test_enriched_reference_load(gauge, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    from importlib import import_module

    w = import_module("weld_lands")

    m = w.drawing("inward", thickness=gauge, order=24)
    model = m.base.fourier(orders=m.orders, enrichment="fixed")
    a = model.solve(w.INCREMENT, geometry="linear")
    b = a.linear_buckling(orders=range(25))
    # Allow 1 kip for the finite slope transition and truncation at n=24.
    assert 1000 / b.reciprocal == pytest.approx(samples()["Patches", "8+20", gauge], abs=1)
