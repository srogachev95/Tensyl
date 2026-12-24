"""Independent checks for signed readings and moving edge sensitivities."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
from tests.test_accuracy import models


def test_partial_output_retains_valid_equilibrium():
    chain, _ = models(contrast=1.5)
    probes = dict(rim=ts.Probe("b", "axial", u=1.0), edge=ts.Probe("b", "M22", u=0.5, theta=0.05))
    control = ts.Accuracy(max_pairs=4, motion=0.2, work=0.1, output=0.1)
    state = chain.solve(
        ts.Case(name="pull", axial_force=1e4), geometry="linear", probes=probes, accuracy=control
    )
    proof = state.convergence
    assert proof.resolved and not proof.complete
    assert proof.quantity("rim")["status"] == "resolved"
    assert proof.quantity("edge")["status"] == "edge_transition"
    assert proof.quantity("unused")["status"] == "unchecked"
    assert proof.outputs().height == 4
    assert proof.history[-1]["basis"]["columns"] == state.model.width
    assert proof.quantity("rim")["estimate"] == probes["rim"](state)


def test_rotation_preserves_paired_force_and_work():
    chain, _ = models(contrast=1.5)
    shell = chain.assembly.parts["b"]
    load = ts.Case(name="pull", axial_force=1e4)
    checks = []
    for angle in (0.0, np.deg2rad(0.44)):
        b = chain.with_regions({"b": (replace(shell.regions[0], angle=angle),)})
        state = b.solve(load, accuracy=ts.Accuracy(max_pairs=2), geometry="linear")
        row = state.convergence.history[-1]
        checks.append([row[key] for key in ("force", "work", "motion")])
    np.testing.assert_allclose(*checks, rtol=2e-5, atol=1e-11)


def test_moving_width_derivative_by_independent_replay():
    chain, _ = models(contrast=1.5)
    m = chain.fourier(orders=(0, 3, 6), enrichment="fixed")
    case = ts.Case(name="pull", axial_force=1e4)

    def solve(model):
        return model.solve(case, geometry="linear")

    probe = ts.Probe("b", "axial", u=1.0)
    k = "b.seam.width"
    g = solve(m).linearize({"rim": probe}, wrt=[k])
    h = 1e-4
    y = [probe(solve(m.resize({k: m.dimensions[k] + d}))) for d in (-h, h)]
    assert g.gradient("rim")[k] == pytest.approx((y[1] - y[0]) / (2 * h), rel=1e-4)
