"""Independent angular discretizations of NASA/TM-2010-216876, Design 1."""

import csv
from pathlib import Path

import numpy as np
import pytest


def samples():
    with (Path(__file__).parents[1] / "benchmarks/land_gauges.csv").open() as f:
        return {
            (row["basis"], row["order"], float(row["thickness"])): float(row["critical"])
            for row in csv.DictReader(f)
        }


def test_gauge_trend_and_close_pair():
    s = samples()
    assert len(s) == 30
    # The old space ranks a thin land higher. Keep this counterexample.
    assert s["Fourier", "48", 0.300] > s["Fourier", "48", 0.325]
    assert s["Patches", "8+20", 0.300] < 2680 < s["Patches", "8+20", 0.325]
    for t in (0.20, 0.25, 0.30, 0.325, 0.35, 0.40):
        # Sub-kip agreement of two angular approximations at fixed meridian mesh.
        assert s["Enriched", "96", t] == pytest.approx(s["Patches", "8+20", t], abs=0.5)
    assert s["Patches", "8+20", 0.325] == pytest.approx(2693, abs=1)


def test_plain_thin_land_at_fixed_order(monkeypatch):
    pytest.importorskip("jax")
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    from importlib import import_module

    w = import_module("weld_lands")

    model = w.drawing("inward", thickness=0.2, order=48)
    state = model.solve(w.INCREMENT, geometry="linear")
    load = state.linear_buckling(orders=range(49))
    np.testing.assert_allclose(1000 / load.reciprocal, samples()["Fourier", "48", 0.2], rtol=2e-6)
