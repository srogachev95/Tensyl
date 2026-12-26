"""Replay the handbook stock study, including row failures and a continuous relaxation."""

import runpy
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pl = pytest.importorskip("polars")

study = runpy.run_path(str(Path(__file__).parents[2] / "docs/examples/scripts/sizing.py"))


def test_screen_retains_skipped_rows_and_separates_the_two_loads():
    trade, stock = study["population"](24)
    assert len(trade) == 2000 and stock["buildable"].sum() == 1220
    selected = stock.filter(pl.col("candidate").is_in([0, 80, 300, 262, 274]))
    results = study["screen"](trade, selected, size=4).sort("candidate")
    assert results["proof"].to_list() == [False, None, True, True, True]
    assert results["factored"].to_list() == [None, None, True, True, False]
    assert 5 in results["factored.orders"][-1]
    stock_model = trade.design(274)
    # Subtract the volume counted twice at each intersection.
    area = 2 * np.pi * 1.5 * 4
    head_area = 4 * np.pi * 1.5**2
    webs = (204 * 4 + 30 * 2 * np.pi * 1.5) * 0.002 - 204 * 30 * 0.002**2
    mass = 2700 * (0.002 * (area + head_area) + 0.025 * webs)
    assert results["mass"][3] == pytest.approx(mass, rel=1.0e-13)
    assert stock_model.assembly.mass == pytest.approx(mass, rel=1.0e-13)


def test_continuous_solution_keeps_counts_rechecks_both_constraints_and_flags_scale():
    trade, _ = study["population"](24)
    base = trade.design(274)
    result, hist = study["refine"](base)
    assert len(hist) > 1
    assert result.assembly.mass < base.assembly.mass
    for key in ("stringer_pitch", "ring_pitch"):
        assert result.dimensions["barrel." + key] == base.dimensions["barrel." + key]
    assert result.dimensions["aft.skin_thickness"] == result.dimensions["forward.skin_thickness"]
    state, _, loss, peak = study["replay"](result.refine(2))
    # Wider order set, doubled mesh and more recovery samples. Both
    # limits should remain active, to sampling and search accuracy.
    assert peak == pytest.approx(study["limit"], rel=0.001)
    assert loss.order == 5 and loss.factor == pytest.approx(study["required"], rel=0.0001)
    assert not loss.modes[0].resolution()[1].needs_review
    assert "meridian_pitch_over_strain_length" in state.resolution()[1].findings


def test_mass_ordered_review_preserves_the_shorter_competing_wave(tmp_path):
    from tensyl import study as api

    trade, stock = study["population"](24)
    ids = [274, 290, 270]
    drawings = trade.candidates().join(stock, on="candidate").filter(pl.col("candidate").is_in(ids))
    checks = study["inspect_stock"](trade, drawings)
    assert checks["candidate"].to_list() == [270, 290, 274]
    assert checks["primary"].to_list() == [False, True, True]
    assert checks["selected"].to_list() == [False, False, True]
    assert checks["order"].to_list() == [5, 4, 5]
    assert "n5" in checks["competitors"][1]
    assert "hoop_pitch_over_half_wave" in checks["other_findings"][1]
    assert "meridian_pitch_over_strain_length" in checks["strength_findings"][2]
    study["export"](tmp_path, trade, checks.row(1, named=True))
    saved = api.read(tmp_path / "candidate-290.yaml")
    model = api.prepare(saved)
    assert sum(
        model.model.dimensions[f"barrel.{k}"] for k in ("web_height", "skin_thickness")
    ) == pytest.approx(0.03)
    import json

    job = json.loads((tmp_path / "candidate-290.json").read_text())["jobs"]["vacuum"]
    (other,) = job["competitors"]
    assert job["order"] == 4 and other["order"] == 5
    assert 1.018 < other["factor"] / job["factor"] < 1.019
    # One hoop half wavelength spans exactly count/(2n) stringer pitches.
    for item in (job, other):
        ratio = item["modes"][0]["resolution"][1]["p_over_response"][1]
        assert 1 / ratio == pytest.approx(168 / (2 * item["order"]), rel=1.0e-10)
    assert (tmp_path / "candidate-290.html").is_file()
