"""Independent published uniform-section anchors for the shell and its load datum."""

import runpy
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
CHECK = runpy.run_path(
    str(Path(__file__).resolve().parents[1] / "benchmarks/orthogrid_cylinders.py")
)


def test_design_one_axial_stiffness_and_linear_mode_pair():
    # NASA/TM-2010-216876, pp. 3–5. Section values are rounded to three
    # significant figures. Allow one unit in the final displayed place.
    model = CHECK["model"](1, "inward")
    s = model.assembly.parts["wall"].section
    assert s.A[0, 0] == pytest.approx(1.67e6, abs=1e4)
    assert s.D[0, 0] - s.B[0, 0] ** 2 / s.A[0, 0] == pytest.approx(1.91e5, abs=1e3)
    value, orders, pair = CHECK["linear_reference"](model, pair=True)
    assert orders == (10,) and pair[0][1] == 4
    assert value == pytest.approx(3034, rel=0.005)
    # Independent dense generalized eigenproblem and the sign change
    # should agree to well within 0.001 kip on this same discrete system.
    assert value == pytest.approx(pair[0][0], abs=0.001)
    assert pair[1][1] == 3 and 0 < pair[1][0] - value < 0.002 * value


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_uniform_orthogrid_placements(side):
    for i, reference in enumerate(CHECK["STAGS"][side], start=1):
        m = CHECK["model"](i, side)
        if (i, side) != (1, "inward"):
            value, _, _ = CHECK["linear_reference"](m)
            # Linear comparison from Tables 2.1 and 6.2. The slenderest
            # wall differs by 1.1%, so retain a 1.3% regression bound.
            assert value == pytest.approx(reference, rel=0.013)
        result = CHECK["updated"](m)
        assert result.status == "bracketed"
        assert result.order == (16 if i == 3 else 10)
        # Different stability operators. Bound observed formulation
        # sensitivity rather than equating nonlinear and linear results.
        assert 1000 * result.factor == pytest.approx(
            reference, rel=0.012 if side == "inward" else 0.042
        )
        assert result.max_residual <= 2e-9
        assert result.modes[0].resolution()[0].needs_review


def test_shifted_end_band_keeps_common_skin_datum():
    for side, sign in [("inward", -1), ("outward", 1)]:
        model = CHECK["model"](1, side, ends=True)
        s = model.assembly.parts["left"].section
        np.testing.assert_allclose(s.B, sign * (0.325 - 0.1) / 2 * s.A, rtol=5e-15)
        state = CHECK["updated"](model)
        assert state.order == 10
        assert max(state.upper_state.joints()["normal_gap"]) < 1e-13


def test_smeared_acreage_and_explicit_angular_lands(monkeypatch):
    root = Path(__file__).resolve().parents[1] / "benchmarks"
    monkeypatch.syspath_prepend(str(root))
    suite = runpy.run_path(str(root / "weld_lands.py"))
    for side in ("inward", "outward"):
        state, check = suite["analysis"](side, elements=24, order=48)
        # Coarse regression level in the convergence study. At order 48
        # the inward model lies 3.5% above the published Table 2.1 value.
        # Further refinement lowers both answers. Keep the measured
        # higher-order residual to prevent taking a coarse match as proof.
        assert check.dominant_order == 12 and check.residual < 1e-5
        assert 1000 * check.factor == pytest.approx(suite["REFERENCE"][side][0], rel=0.04)
        assert 1000 * check.factor < CHECK["STAGS"][side][0]
        assert state.equilibrium_error(orders=range(0, 61, 6)) > 0.01
        assert state.pickup("wall", u=0.5)["pickup"][0] > 2.0


def test_clustered_sector_modes_on_the_updated_branch(monkeypatch):
    # Four work ratios in [0.547025, 0.547098] at this intermediate
    # compression stalled restarted Lanczos with its default basis.
    # The lowest pair differ by roughly 1e-8. Compare with a separate
    # four-vector extraction and allow either orientation of that pair.
    from dataclasses import replace

    root = Path(__file__).resolve().parents[1] / "benchmarks"
    monkeypatch.syspath_prepend(str(root))
    suite = runpy.run_path(str(root / "weld_lands.py"))
    model = suite["drawing"]("inward", elements=48, order=48)
    case = replace(suite["INCREMENT"], axial_force=-3e6 * 0.28251000646294)
    result = model.solve(case).stability(orders=range(49), tolerance=1.0e-8)
    assert result.ratio == pytest.approx(0.547025185551, abs=1.0e-7)
    assert result.residual < 1.0e-7


def test_selected_nasa_drawings_and_reflection(monkeypatch):
    root = Path(__file__).resolve().parents[1] / "benchmarks"
    monkeypatch.syspath_prepend(str(root))
    suite = runpy.run_path(str(root / "weld_lands.py"))
    rows = list(suite["specimens"](True))
    assert len({r[:-1] for r in rows}) == len(rows) == 42
    assert [r[-1] for r in rows if r[-1]] == [
        3034,
        2693,
        4429,
        4077,
        4898,
        4326,
        7079,
        6532,
        698,
        599,
        932,
        888,
    ]
    for design, side, w, t, ecc, _ in rows:
        if not w:
            continue
        m = suite["drawing"](
            side, design=design, width=w, thickness=t, eccentricity=ecc, elements=2, order=6
        )
        stock = m.regions["wall", "land"]
        panel = m.base.assembly.parts["wall"]
        assert stock.area(panel) == pytest.approx(6 * w * 162)
        g = CHECK["DIMENSIONS"][design - 1][0]
        z = (g - t) * (0.5 - ecc) * (1 if side == "inward" else -1)
        np.testing.assert_allclose(stock.section.B, z * stock.section.A, atol=1e-8)
        assert m.mass == pytest.approx(
            panel.area * panel.section.areal_mass
            + 6 * w * 162 * (0.098 * t - panel.section.areal_mass)
        )


def test_stored_benchmarks_retain_unresolved_edges_and_support_drift_checks(monkeypatch):
    root = Path(__file__).resolve().parents[1] / "benchmarks"
    monkeypatch.syspath_prepend(str(root))
    suite = runpy.run_path(str(root / "weld_lands.py"))
    for elements, order, trends in ((24, 96, True), (48, 240, False)):
        stored = suite["baseline"](elements, order)
        table = list(suite["specimens"](trends))
        assert set(stored) == {r[:-1] for r in table}
        for *params, nasa in table:
            row = stored[tuple(params)]
            assert row["reference"] == nasa
            assert suite["matches"](row, row)
            assert not suite["matches"](dict(row, prediction=row["prediction"] * 1.01), row)
            if row["width"]:
                assert row["angular_check"] == "unresolved"
                assert not suite["matches"](dict(row, angular_check="force_only"), row)
                assert row["wider"] > 1.0e-3
                assert not suite["matches"](dict(row, wider=0.0), row)
    # Execute an independent fresh drawing and compare its signed error.
    fresh = suite["comparisons"](24, 96, False)
    first = next(fresh)
    landed = next(fresh)
    for row in (first, landed):
        ref = suite["baseline"](24, 96)[suite["identity"](row)]
        assert suite["matches"](row, ref)
    assert first["difference"] == pytest.approx(first["prediction"] / 3034 - 1)


def test_automatic_window_replays_the_published_drawing_and_preserves_edge_failure(monkeypatch):
    import tensyl as ts

    root = Path(__file__).resolve().parents[1] / "benchmarks"
    monkeypatch.syspath_prepend(str(root))
    suite = runpy.run_path(str(root / "weld_lands.py"))
    model = suite["drawing"]("inward", elements=24, order=48)
    controls = ts.Accuracy(max_order=48, max_pairs=8, enrichment="off")
    fixed = model.solve(CHECK["INCREMENT"], geometry="linear")
    auto = model.base.solve(CHECK["INCREMENT"], geometry="linear", accuracy=controls)
    assert auto.convergence.status == "order_limit"
    assert auto.model.orders == model.orders
    row = auto.convergence.history[-1]
    # A proportional guard adds four pairs at this cutoff. Keep the
    # original two-pair test as a separate lower bound on the imbalance.
    assert row["checked"][-4:] == [54, 60, 66, 72]
    assert fixed.equilibrium_error(orders=range(0, 61, 6)) > 0.01
    assert row["force"] == pytest.approx(fixed.equilibrium_error(orders=range(0, 73, 6)), rel=1e-8)
    np.testing.assert_allclose(auto._q, fixed._q, rtol=1e-7, atol=1e-12)
    # Automatic stability must also check outside a manually prescribed
    # equilibrium, even if that space contains the dominant mode.
    prediction = fixed.linear_buckling(accuracy=controls)
    assert prediction.convergence.status == "unresolved_equilibrium"
    assert prediction.convergence.history[-1]["equilibria"][0]["force"] > 0.01
    assert prediction.factor is None
    assert 1e3 / prediction.reciprocal == pytest.approx(2693, rel=0.04)
