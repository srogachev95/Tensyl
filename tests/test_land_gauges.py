"""Independent angular discretizations of NASA/TM-2010-216876, Design 1."""

import csv
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts


def _landed(*, thickness=0.03, surface=None, enrichment="fixed", graph=False, **changes):
    material = ts.IsotropicMaterial(70e9, 0.25, density=2700, alpha=23e-6)
    wall = ts.prepare(ts.Skin(thickness=0.02, material=material))
    weld = ts.prepare(ts.Skin(thickness=thickness, material=material))
    band = ts.Pattern(count=3, width=0.1).region("seam", weld)
    shell = ts.Shell(
        surface=surface or ts.Cylinder(1.0, 2.0),
        elements=3,
        section=wall,
        regions=(replace(band, **changes),),
    )
    if graph:
        base = ts.Assembly({"b": shell}, rings={}).prepare(
            supports={"b.start": ts.Edge.clamped(), "b.end": ts.Edge()}
        )
    else:
        base = ts.Assembly({"b": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    return base.fourier(orders=(0, 3, 6), enrichment=enrichment)


@pytest.fixture
def angular_cache():
    pytest.importorskip("numba")
    from tensyl.shells.analysis.coupled import AngularCache

    return AngularCache()


@pytest.mark.parametrize("graph", [False, True])
def test_angular_cache_reuses_geometry_across_gauges(angular_cache, graph):
    with angular_cache.activate():
        a = _landed(graph=graph)
        family = a.space.extend((0, 1, 2, 4, 5), 65, 1, phase=1)
    with angular_cache.activate():
        b = _landed(thickness=0.04, graph=graph)
        wider = _landed(width=0.13, graph=graph)
        assert b.space.extend((0, 1, 2, 4, 5), 65, 1, phase=1) is family
    assert a.space is b.space
    assert wider.space is not a.space
    x, y, z = (model._projection.strips[0] for model in (a, b, wider))
    assert x.phi is y.phi and x.theta is y.theta
    assert not np.array_equal(z.phi, x.phi)
    assert not np.array_equal(x.abd, y.abd)
    assert not np.array_equal(x.thermal, y.thermal)


def test_angular_cache_distinguishes_owners_and_cyclic_spaces(angular_cache):
    with angular_cache.activate():
        model = _landed()
        space = model.space
        renamed = _landed(name="joint").space
        assert renamed.knots == space.knots
        assert renamed.record()["owners"][0]["owner"] == "b/joint"
        other = model.base.fourier(orders=(0, 3), enrichment="fixed").space
        full = space.extend(range(7), 65, 1)
        assert full.sector_record["orders"] == [0, 3, 6]
        assert other.extend(range(7), 65, 1).sector_record["orders"] == [0, 3]
        assert space.extend(range(7), 66, 1).minimum == 66
        assert space.extend(range(7), 65, 1, cutoff=9).cutoff == 9
        assert space.extend(range(7), 65, 1, phase=1).phase == 1


@pytest.mark.parametrize("enrichment", ["off", "fixed"])
def test_angular_cache_follows_cut_taper_and_quadrature(angular_cache, enrichment):
    def strip(radius=1.4, length=2.0, start=0.17, **changes):
        return _landed(
            surface=ts.ConicalFrustum(1.0, radius, length),
            enrichment=enrichment,
            start=start,
            end=0.79,
            **changes,
        )._projection.strips[0]

    with angular_cache.activate():
        original = strip()
        for change in (
            dict(radius=1.5),
            dict(start=0.22),
            dict(angle=0.12),
            dict(quadrature=60),
            dict(width=0.12),
            dict(width=None, span=0.1),
        ):
            altered = strip(**change)
            assert not np.array_equal(original.theta, altered.theta)
        longer = strip(length=3.0)
        assert original.phi is longer.phi
        assert not np.array_equal(original.weights, longer.weights)
    independent = strip(length=3.0)
    np.testing.assert_array_equal(longer.weights, independent.weights)
    np.testing.assert_array_equal(longer.phi, independent.phi)


def test_angular_cache_is_local_even_after_an_exception(angular_cache):
    from tensyl.shells.analysis.coupled import AngularCache

    with angular_cache.activate():
        space = _landed().space
        with pytest.raises(ValueError, match="overlap"), AngularCache().activate():
            assert _landed().space is not space
            _landed(width=3.0)
        assert _landed().space is space
    assert _landed().space is not space


def test_angular_cache_releases_old_strip_geometry(angular_cache):
    from weakref import ref

    with angular_cache.activate():
        model = _landed()
        space = ref(model.space)
        phi = ref(model._projection.strips[0].phi)
        del model
        assert space() is not None and phi() is not None
        for width in np.linspace(0.11, 0.19, 65):
            _landed(width=width)
        assert space() is None and phi() is None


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
    pytest.importorskip("numba")
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    from importlib import import_module

    w = import_module("weld_lands")

    model = w.drawing("inward", thickness=0.2, order=48)
    state = model.solve(w.INCREMENT, geometry="linear")
    load = state.linear_buckling(orders=range(49))
    np.testing.assert_allclose(1000 / load.reciprocal, samples()["Fourier", "48", 0.2], rtol=2e-6)


def test_production_matrix_preserves_qualification_gaps():
    import json

    path = Path(__file__).parents[1] / "benchmarks/enriched_lands.jsonl"
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    assert len(rows) == 54 and len({r["revision"] for r in rows}) == 1
    assert len([r for r in rows if r["NASA"] and r["cutoff"] >= 48]) == 12
    matrix = {
        r["thickness"]: r
        for r in rows
        if r["design"] == 1
        and r["side"] == "inward"
        and r["cutoff"] == 48
        and r["width"] == 4
        and not r["eccentricity"]
    }
    assert len(matrix) == 6
    for t, row in matrix.items():
        assert row["estimate"] == pytest.approx(samples()["Patches", "8+20", t], abs=1.0)
    assert matrix[0.3]["estimate"] < 2680 < matrix[0.325]["estimate"]
    assert min(matrix[t]["motion"] for t in (0.30, 0.325)) > 0.001
    for r in rows:
        if r["NASA"] and r["width"] and r["side"] == "outward":
            assert r["estimate"] < 0.98 * r["NASA"]


def test_production_pilot_retains_projection_failures_and_independent_ranking():
    import json

    root = Path(__file__).parents[1] / "benchmarks"
    archived = [json.loads(r) for r in (root / "enriched_lands.jsonl").read_text().splitlines()]
    patterned = [r for r in archived if "motion" in r]
    assert len(patterned) == 48
    assert sum(r["motion"] > 0.001 for r in patterned) == 39
    assert sum(r["force"] > 0.001 >= r["motion"] for r in patterned) == 2
    pilot = [json.loads(r) for r in (root / "sizing_pilot.jsonl").read_text().splitlines()]
    series = {(tuple(r["drawing"]), r["cutoff"]): r for r in pilot}
    assert len(series) == 21
    assert sum(r["status"] == "unresolved" for r in pilot) == 2
    for (drawing, n), row in series.items():
        if n != 48:
            continue
        assert row["predicted"]["component"] == "radial_slope"
        fine = series[drawing, 96]
        # Regression envelopes on this fixed mesh, not production tolerances.
        assert fine["estimate"] == pytest.approx(row["estimate"], rel=4e-4)
        assert fine["rib"] == pytest.approx(row["rib"], abs=0.06)
        if drawing[:3] == (1, "inward", 4):
            t = drawing[3]
            ref = samples()["Patches", "8+20", t]
            assert fine["estimate"] == pytest.approx(ref, abs=0.5)
            assert (fine["estimate"] > 2680) == (ref > 2680)


def test_paired_comparisons_against_independent_patch_solution():
    from itertools import combinations

    from tensyl.shells.results.sizing import separation

    s = samples()
    for basis in ("Fourier", "Enriched"):
        accepted = 0
        for pair in combinations((0.2, 0.25, 0.3, 0.325, 0.35, 0.4), 2):
            old = tuple(s[basis, "48", t] for t in pair)
            new = tuple(s[basis, "96", t] for t in pair)
            ref = tuple(s["Patches", "8+20", t] for t in pair)
            _, eligible, _ = separation(new, old, 0, 0.005)
            if eligible:
                accepted += 1
                assert (new[1] - new[0]) * (ref[1] - ref[0]) > 0
        assert accepted == (15 if basis == "Enriched" else 0)


def test_stringer_peak_decisions_hold_on_wider_pilot():
    import json

    root = Path(__file__).parents[1] / "benchmarks"
    peaks = [json.loads(line) for line in (root / "sizing_peaks.jsonl").read_text().splitlines()]
    pilot = [json.loads(line) for line in (root / "sizing_pilot.jsonl").read_text().splitlines()]
    assert [row["drawing"] for row in peaks] == [row["drawing"] for row in pilot[1::3]]
    assert sum(row["quality"] == "settled" for row in peaks) == 3
    assert peaks[-1]["quality"] == "settled"  # Held-out narrow land
    for row in peaks:
        if row["quality"] == "settled":
            assert row["value"] == pytest.approx(row["reference"], rel=0.005)
            assert not row["edge_transition"]
        if abs(row["reference"] / row["value"] - 1) > 0.005:
            assert row["quality"] == "estimate"
    # Comparing the extrema alone would have missed the moving compression peak.
    for row in peaks[:2]:
        assert abs(row["value"] - row["coarse"]) < 0.005 * abs(row["value"]) < row["cross_change"]
        assert row["reason"] == "changing"
    assert peaks[5]["reason"] == "edge_transition"
