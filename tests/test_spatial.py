"""Keep the independent six-land shell and its datum comparisons reproducible."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("scipy")

from scipy.linalg import eigh


@pytest.fixture(scope="module")
def spatial():
    with pytest.MonkeyPatch.context() as paths:
        paths.syspath_prepend(str(Path(__file__).parents[1]))
        yield import_module("benchmarks.wavelet.spatial")


@pytest.fixture(scope="module")
def shell(spatial):
    abd = spatial.sections(0.10, 1.30, 7, 3, -1, 0.325, -0.1125)
    return spatial.Patch(107.95, 4, abd, 5, 5, 2)


def test_cartesian_translation_has_no_first_or_second_work(spatial):
    radius = 3.4
    v = np.array([0.2, 0.3, -0.8])
    u = np.zeros((6, 3))
    u[0] = v
    u[2] = np.cross([1, 0, 0], v) / radius
    u[5] = np.cross([1, 0, 0], u[2]) / radius
    B, H = spatial.forms(radius)
    np.testing.assert_allclose(B @ u.ravel(), 0, atol=1e-14)
    np.testing.assert_allclose(u.ravel() @ H @ u.ravel(), 0, atol=1e-14)


@pytest.mark.parametrize("phase", range(4))
def test_open_splines_match_radial_slopes_and_end_work(shell, phase):
    P = shell.restrict(phase)
    q = (P @ np.random.default_rng(59).normal(size=P.shape[1])).reshape(
        shell.x.size, shell.y.size, 3
    )
    rotation = np.exp(1j * phase * np.pi / 3)
    np.testing.assert_allclose(q[:, -1], rotation * q[:, 0], atol=1e-12)
    np.testing.assert_allclose(q[0], 0)
    np.testing.assert_allclose(q[-1, :, 1:], 0)
    np.testing.assert_allclose(q[-1, :, 0], q[-1, 0, 0] if phase == 0 else 0)
    np.testing.assert_allclose(q[[1, -2], :, 2], 0)
    points = np.array([0, shell.period, np.nextafter(shell.width, 0), shell.width])
    slopes = q.transpose(2, 0, 1) @ shell.y.basis(points, nu=1).T
    np.testing.assert_allclose(slopes[2, :, 1], rotation * slopes[2, :, 0], atol=1e-12)
    np.testing.assert_allclose(slopes[2, :, 2], slopes[2, :, 3], atol=1e-12)
    assert np.linalg.norm(slopes[:2, :, 2] - slopes[:2, :, 3]) > 1


def test_sparse_spatial_pencil_matches_dense_and_detects_an_omitted_mode(spatial, shell):
    q, data = shell.preload()
    assert data["start_kip"] == pytest.approx(1000, abs=1e-6)
    assert data["shortening"] > 0 and data["balance"] < 1e-9
    G = shell.geometric(q)
    P = shell.restrict(1).toarray()
    K = P.conj().T @ (shell.K @ P)
    mu = eigh(-P.conj().T @ (G @ P), K, eigvals_only=True)
    expected = 1000 / mu[:-4:-1]
    gap = (expected[1] + expected[2]) / 2
    values, _, residual = spatial.first(shell, G, 1, gap=gap)
    np.testing.assert_allclose(values, expected, rtol=1e-8)
    assert residual < 1e-7
    with pytest.raises(ArithmeticError, match="gap"):
        spatial.first(shell, G, 1, 2, gap)


def test_same_land_three_drawn_offsets(spatial):
    pytest.importorskip("numba")
    datum = import_module("benchmarks.wavelet.datum")
    from benchmarks.wavelet.review import rows

    records = rows("datum/position")
    keys = {(r["side"], r["design"], r["location"]) for r in records}
    assert len(keys) == len(records) == 18
    for r in records:
        side, design, label = r["side"], r["design"], r["location"]
        c = datum.position(side, design, label)
        t = datum.DIMENSIONS[design - 1][0]
        z = {"flush": (0.325 - t) / 2, "middle": 0.325 / 2, "far": (0.325 + t) / 2}[label]
        assert r["offset_in"] == pytest.approx(z if side == "outward" else -z)
        assert datum.offset(c) == pytest.approx(r["offset_in"])
        assert r["status"] == "compared" and r["section"]["force_error"] < 1e-6
        assert r["kip"] == pytest.approx(min(r["phases"]), rel=1e-7)
        assert r["published_kip"] == datum.PUBLISHED[side][design - 1]
        assert r["fixed_mode48"]["both_kip"] >= r["split48"]["kip"] * (1 - 1e-7)
        if label == "middle":
            if side == "outward":
                assert abs(r["difference_pct"]) < 0.11
            else:
                assert r["difference_pct"] < -1
        if label == "flush" and side == "outward":
            assert r["difference_pct"] < -3


def test_complex_pivots_can_be_checked_in_real_coordinates(spatial, monkeypatch):
    from scipy.sparse import csc_matrix

    def reject_complex(matrix):
        if np.iscomplexobj(matrix):
            raise ArithmeticError("ambiguous")
        return original(matrix)

    original = spatial.decompose
    monkeypatch.setattr(spatial, "decompose", reject_complex)
    record = []
    assert spatial.inertia(csc_matrix([[1, 2j], [-2j, 1]]), record) == 1
    assert record == ["ambiguous"]
    with pytest.raises(ArithmeticError, match="inertia"):
        spatial.inertia(csc_matrix([[1, 1j], [-1j, 1 + 1e-12]]))


def test_spatial_sweep_checks_stress_before_phase_and_shape(spatial):
    from benchmarks.wavelet.review import rows

    runs = rows("datum/spatial")
    assert len(runs) == 16
    drawings = {}
    for row in runs:
        key = (row["side"], row["design"], round(row["offset_in"], 4))
        drawings.setdefault(key, []).append(row)
        assert row["status"] == "compared"
        assert row["rms_N11_ratio"] < 1e-6 and row["balance"] < 1e-8
        assert row["common_pickup"] == pytest.approx(row["pickup"], rel=1e-6)
        for prefix in ("common_", ""):
            assert row[prefix + "start_kip"] == pytest.approx(1000, abs=0.001)
            assert row[prefix + "section_kip"] == pytest.approx(-1000, abs=0.001)
        assert abs(row["difference_pct"]) < 0.02
        assert row["min_squared_cosine"] > 0.99
        assert row["real"] == (2 if row["side"] == "inward" else 12)
        assert [p["phase"] for p in row["phases"]] == list(range(4))
        assert sum(p["real"] for p in row["phases"]) == row["real"]
        for p in row["phases"]:
            assert p["residual"] < 1e-6
            for name in ("common_kip", "spatial_kip"):
                assert len(p[name]) == p["real"] // p["copies"] + 1
                assert p[name][-1] > row["gap_kip"]
                assert all(load < row["gap_kip"] for load in p[name][:-1])
    assert set(drawings) == {
        ("inward", 1, -0.1125),
        ("outward", 1, 0.1125),
        ("outward", 1, 0.1625),
        ("outward", 2, -0.02),
    }
    for first, axial, angular, rule in drawings.values():
        a, b, c, d = (r["mesh"] for r in (first, axial, angular, rule))
        assert a[0] < b[0] == c[0] and a[1:] == b[1:] and b[1] < c[1] and b[2] < c[2]
        assert d == [*c, 2]
        assert angular["spatial_kip"] == pytest.approx(rule["spatial_kip"], rel=1e-9)
