"""Shell results recorded before the layered wall replaced section preparation."""

import json
import runpy
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
pytest.importorskip("polars")
ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "tests/data/wall_shell_reference.json").read_text())


def tank():
    example = runpy.run_path(str(ROOT / "benchmarks/assembly.py"))
    model = example["tank"](DATA["elements_per_head"])
    return model, example["wall"], example["probes"]


def readings():
    model, _, probes = tank()
    state = model.solve(ts.Case(name="fill", **DATA["load"]))
    assert state.residual < 1e-8
    return [model.assembly.mass, *(p(state) for p in probes.values())]


def population():
    model, barrel, probes = tank()
    skin, height, width = np.array(DATA["axes"])
    walls = barrel.resize(
        skin_thickness=skin[:, None, None],
        stringer_width=width[None, None, :],
        web_height=np.asarray(height[None, :, None]) - np.asarray(skin[:, None, None]),
    )
    trade = model.sweep({"barrel": walls})
    assert trade.shape == (2, 2, 2)
    case = ts.Case(name="fill", **DATA["load"])
    out = trade.solve(case, probes=probes, orders=range(9), size=3)
    assert out["converged"].all() and out["orders_positive"].all()
    return out.select("mass", *probes).to_numpy().tolist()


def critical():
    example = runpy.run_path(str(ROOT / "docs/examples/scripts/critical.py"))
    check = example["model"].buckling(
        example["compression"],
        preload=example["pressure"],
        orders=range(35),
        intervals=4,
        rtol=1e-7,
    )
    assert check.order == 11
    keys = ("tube.skin_thickness", "preload.pressure", "increment.axial_force")
    slopes = check.linearize(wrt=keys)
    return [slopes.factor, *(slopes.gradient[k] for k in keys)]


def landed():
    module = import_module("weld_lands")
    shell = module.drawing(**DATA["land"])
    state = shell.base.fourier(orders=shell.orders, enrichment="fixed").solve(
        module.INCREMENT, geometry="linear"
    )
    mode = state.linear_buckling(orders=range(49))
    assert mode.status == "predicted" and mode.factor is not None
    return [1000 * mode.factor, mode.dominant_order]


def test_tank_equilibrium():
    np.testing.assert_allclose(readings(), DATA["tank"], rtol=2e-10)


def test_three_independent_drawing_dimensions():
    np.testing.assert_allclose(population(), DATA["population"], rtol=2e-10)


def test_critical_multiplier_and_slopes():
    np.testing.assert_allclose(critical(), DATA["critical"], rtol=1e-7)


def test_six_land_frozen_load(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "benchmarks"))
    load, order = landed()
    assert load == pytest.approx(DATA["landed"][0], abs=0.02)
    assert order == DATA["landed"][1]
