"""Independent dense order set, unresolved discontinuities and seed compatibility."""

import runpy
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
pl = pytest.importorskip("polars")
EXAMPLE = Path(__file__).resolve().parents[1] / "docs/examples/scripts/enrich.py"


def test_moving_peak_alone_would_stop_too_early():
    d = runpy.run_path(str(EXAMPLE))
    initial, check = d["initial"], d["check"]
    assert initial.model.orders == (0, 1)
    assert check.status == "balanced" and check.error is None
    assert check.history["wider_residual"][0] > 0.004
    assert check.history["wider_residual"][-1] < 1e-5
    assert check.history["settled"][-2] and check.history["wider_residual"][-2] > 1e-5
    assert check.solution.model.orders[-1] < 12
    assert check.spectrum["order"][-1] == 15
    assert check.responses.height == 2 * check.history.height
    full = d["beam"].fourier(orders=range(13)).solve(initial.case, loads=initial.loads)
    assert check.solution.loads == initial.loads
    for name, p in d["targets"].items():
        row = check.responses.filter(name=name).row(-1, named=True)
        assert row["settled"]
        assert row["value"] == pytest.approx(p(full), rel=1.0e-6)
    # Make a displaced harmonic nonzero in the seed, then insert
    # intermediate orders. Both signed phases must keep their order.
    probe = ts.Probe("wall", "radial", u=0.7, theta=0.234)
    action = ts.RingLoad(order=3, cosine=(0.0, 160.0, 0.0), sine=(0.0, 600.0, 0.0))
    seed = d["beam"].fourier(orders=[0, 3]).solve(initial.case, loads=[action])
    model = d["beam"].fourier(orders=range(5))
    a = model.solve(initial.case, loads=[action], initial=seed, tolerance=1e-10)
    b = model.solve(initial.case, loads=[action], tolerance=1e-10)
    assert probe(a) == pytest.approx(probe(b), rel=1.0e-9)
    with pytest.raises(ValueError, match="every equilibrium order"):
        seed.model.solve(initial.case, loads=[action], initial=b)


def test_do_not_consume_the_harmonics_reserved_for_verification():
    metal = ts.IsotropicMaterial(70.0e9, 0.30, density=2700.0)
    shell = ts.Shell(
        surface=ts.Cylinder(1.5, 4),
        section=ts.prepare(ts.Skin(material=metal, thickness=0.002)),
        elements=12,
    )
    base = ts.Assembly({"tube": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())
    land = ts.Land(
        section=ts.prepare(ts.Skin(material=metal, thickness=0.004, offset=-0.001)),
        count=10,
        width=0.075,
    )
    source = base.with_regions({"tube": (land,)}).fourier(orders=(0, 10))
    case = ts.Case(name="pressure", pressure=5.0e4, caps=True)
    start = source.solve(case, geometry="linear")
    reports = start.enrich(through=40, guard=2, add=3)
    assert reports.status == "order_limit"
    assert reports.solution.model.orders == (0, 10, 20, 30, 40)
    assert reports.spectrum.filter(retained=False)["order"].to_list() == [50, 60]
    assert reports.history["wider_residual"][-1] > 0.01 > reports.solution.residual
    exact = (
        base.with_regions({"tube": (land,)})
        .fourier(orders=(0, 10, 20, 30, 40))
        .solve(case, geometry="linear")
    )
    np.testing.assert_allclose(reports.solution._q, exact._q, atol=1.0e-11)
    limited = start.enrich(through=40, guard=2, add=1, max_steps=1)
    assert limited.status == "step_limit"
    eligible = reports.history["added"][1]
    assert limited.history["added"][1][0] in eligible
    assert (
        limited.history["added"][1][0]
        == start.equilibrium_spectrum(orders=range(0, 61, 10))
        .filter(~pl.col("retained") & (pl.col("order") <= 40))
        .sort("residual", descending=True)["order"][0]
    )
    with pytest.raises(ValueError, match="multiple"):
        start.enrich(through=35)
    with pytest.raises(ValueError, match="positive integer"):
        start.enrich(through=30, guard=0)
    with pytest.raises(ValueError, match="angles"):
        start.enrich(through=40, probes={"x": ts.Peak("tube", "N11", angles=9, region="land")})
    with pytest.raises(ValueError, match="atol"):
        start.enrich(through=30, atol={"other": 0.01})
