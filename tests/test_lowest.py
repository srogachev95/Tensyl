"""Verify the discrete lower bound independently of any shell loading convention."""

import numpy as np
import pytest

pytest.importorskip("numba")
from scipy.linalg import eigh

from tensyl.shells.solve import lowest as search
from tensyl.shells.solve.lowest import lowest
from tensyl.shells.system import families


def lower(matrix, width):
    band = np.zeros((width, len(matrix)), order="F")
    for i in range(width):
        band[i, : len(matrix) - i] = np.diag(matrix, -i)
    return band


def test_compensated_product_includes_both_triangles_and_ignores_padding():
    from math import fsum

    A = np.array(
        [
            [3.0, 1e16, 0.0, 0.0],
            [1e16, 1.0, -1e16, 0.0],
            [0.0, -1e16, 2.0, 2.0],
            [0.0, 0.0, 2.0, 1.0],
        ]
    )
    band = lower(A, 2)
    band[1, -1] = np.nan
    v = np.array([1.0, 1.0, 1.0, -0.25])
    expected = [fsum(row * v) for row in A]
    assert expected[1] == 1.0
    np.testing.assert_array_equal(search._compensated(band, v), expected)


def test_correct_a_small_residual_and_certify_the_new_quotient(monkeypatch):
    A = lower(np.diag([-2.0, 1.0, 3.0]), 1)
    B = lower(np.eye(3), 1)
    monkeypatch.setattr(search, "_lanczos", lambda *_: (np.array([1.0, 1e-6, 0.0]), 1))
    result = lowest(A, B, below=-2.00001)
    assert result.products == 7 and result.factorizations == 3
    assert result.value == pytest.approx(-2, abs=1e-12)
    assert result.bound < -2
    assert result.residual <= 1e-9
    assert np.linalg.norm((A[0] - result.value) * result.vector) < 2e-9


def test_residual_correction_cannot_certify_a_higher_invariant_subspace(monkeypatch):
    A = lower(np.diag([-2.0, -1.0, 3.0]), 1)
    B = lower(np.eye(3), 1)
    monkeypatch.setattr(search, "_lanczos", lambda *_: (np.array([0.0, 1.0, 1e-6]), 1))
    with pytest.raises(ArithmeticError, match="certify"):
        lowest(A, B, below=-2.00001)


def test_lowest_ignores_a_misleading_start():
    rng = np.random.default_rng(325)
    n = 400
    L = np.diag(rng.uniform(0.8, 1.2, n)) + np.diag(rng.normal(scale=0.1, size=n - 1), -1)
    values = rng.uniform(0.01, 1.0, n)
    values[[9, 308]] = [-0.45, -0.44999]
    A = (L * values) @ L.T
    B = L @ L.T
    w, v = eigh(A, B, subset_by_index=(0, 1))
    result = lowest(lower(A, 2), lower(B, 2), below=w[1] - 1e-7, start=v[:, 1])
    assert result.value == pytest.approx(w[0], abs=1e-10)
    assert 0 < result.value - result.bound < 1e-6
    assert result.bound < w[0]
    assert result.residual < 1e-9
    assert result.factorizations >= 3 and result.products > 0
    np.testing.assert_allclose(A @ result.vector, result.value * (B @ result.vector), atol=1e-10)


def test_lowest_when_every_value_is_negative():
    B = lower(np.diag(np.arange(1.0, 18.0)), 2)
    result = lowest(-B, B, below=0.0)
    assert result.value == pytest.approx(-1.0)
    assert result.bound < -1.0


def test_short_projection_cannot_hide_a_lower_mode(monkeypatch):
    # A projection that missed the isolated mode proposes an inadmissible shift.
    A = lower(np.diag([-8.0, -1.0, 0.0, 2.0]), 2)
    B = lower(np.eye(4), 2)
    direct = lowest(A, B, below=0.0, probe=True)
    assert direct.bound < -8.0
    assert direct.value == pytest.approx(-8.0)
    monkeypatch.setattr(search, "_estimate", lambda *_: (-1.02, 4))
    recovered = lowest(A, B, below=0.0, probe=True)
    assert recovered.bound < -8.0
    assert recovered.value == pytest.approx(-8.0)
    assert recovered.factorizations > direct.factorizations
    assert recovered.products > 4


def test_preload_and_compact_scatter_keep_the_same_free_stiffness():
    from tensyl.shells.system.band import Band

    w = 5
    ids = np.array([np.arange(12), np.arange(6, 18)])
    indices = (ids[:, :, None] * w + np.arange(w)).reshape(2, -1)
    fixed = np.array([0, 6, 13, 48, 71, 89])
    blocks = np.random.default_rng(703).normal(size=(2, 12 * w, 12 * w))
    blocks += blocks.swapaxes(1, 2)
    conventional = Band(indices, 18 * w, fixed)
    direct = families.StripBand(indices, 18 * w, fixed)
    for diagonal in (0.0, 1.0):
        expected = conventional.assemble(blocks, diagonal=diagonal)
        actual = direct.assemble(blocks, diagonal=diagonal)
        assert actual.flags.f_contiguous
        np.testing.assert_allclose(actual, expected, atol=1e-14)
    assert "bins" not in vars(direct) and "mask" not in vars(direct)
    dense = np.zeros((18 * w, 18 * w))
    for idx, matrix in zip(indices, blocks, strict=True):
        dense[np.ix_(idx, idx)] += matrix
    free = np.delete(np.arange(len(dense)), fixed)
    compact = families.compact_elastic(blocks, ids, w, fixed, ())
    np.testing.assert_allclose(compact, lower(dense[np.ix_(free, free)], len(compact)))


@pytest.mark.parametrize("below", [1e-20, -1e-20])
def test_shift_near_zero_can_reach_a_negative_mode(below):
    result = lowest(-np.ones((1, 1)), np.ones((1, 1)), below=below)
    assert result.value == pytest.approx(-1.0)
    assert result.bound < -1.0


@pytest.mark.parametrize("weights", [[1.0, 1.0], [1e-12, 1e12]])
def test_near_zero_shift_with_dominant_coupling(weights):
    # Scaling the second coordinate against the first leaves the two
    # generalized eigenvalues equal to 1e-15 ± 1.
    B = np.diag(weights)
    A = 1e-15 * B
    A[1, 0] = A[0, 1] = 1.0
    result = lowest(lower(A, 2), lower(B, 2), below=1e-20)
    assert result.value == pytest.approx(1e-15 - 1, abs=1e-12)
    assert result.bound < 1e-15 - 1
    assert result.residual < 1e-9


def test_retry_after_a_missed_mode_at_zero(monkeypatch):
    # The coordinate quotients are all zero while the off-diagonal
    # pair has eigenvalues ±1e8. Force an exact but noncritical first
    # vector so the failed certificate restarts at nearly zero.
    solve = search._lanczos

    def missed(*args):
        monkeypatch.setattr(search, "_lanczos", solve)
        return np.array([0.0, 0.0, 1.0]), 0

    monkeypatch.setattr(search, "_lanczos", missed)
    A = np.array([[0.0, 0.0, 0.0], [1e8, 0.0, 0.0]])
    result = lowest(A, lower(np.eye(3), 2), below=-2e8)
    assert result.value == pytest.approx(-1e8)
    assert result.bound < -1e8


def test_lowest_rejects_an_indefinite_mass():
    B = np.ones((1, 8))
    B[0, 4] = -1
    with pytest.raises(ArithmeticError):
        lowest(np.ones_like(B), B, below=0.0)


def test_loss_point_has_a_scale_even_when_both_actions_vanish():
    result = lowest(np.arange(12.0)[None], np.ones((1, 12)), below=-0.1)
    assert result.value == pytest.approx(0, abs=1e-14)
    assert result.bound < 0
    assert result.residual < 1e-12


def test_missed_mode_forces_another_search():
    B = np.ones((1, 80))
    A = np.arange(1.0, 81.0)[None, :]
    # An exact wrong eigenvector spans an invariant subspace.
    result = lowest(A, B, below=0.99, start=np.eye(80)[1])
    assert result.value == pytest.approx(1.0, abs=1e-12)
    assert result.bound < 1.0


def test_real_families_cover_each_order_once():
    assert families.split(range(13), 6) == {
        0: (0, 6, 12),
        1: (1, 5, 7, 11),
        2: (2, 4, 8, 10),
        3: (3, 9),
    }
    assert families.band_bytes(150, 45) == 3 * 8 * 6750 * 540


@pytest.mark.parametrize("constant", [True, False])
def test_sector_bands_against_full_projection(constant):
    rng = np.random.default_rng(128)
    ids = np.array([np.arange(12), np.arange(6, 18)])
    w = 4
    fixed = np.array([2, 7, 66])
    ties = ((4, 7, -1.0),)
    H = rng.normal(size=(2, 1 if constant else 5, 36, 36))
    H = H + H.swapaxes(-1, -2)
    phi = rng.normal(size=(2, 5, 3, w))
    strip = rng.normal(size=(1, 2, 5, 3, w))
    terms = [(slice(None), H, phi), (slice(1, 2), H[1:], strip)]
    dense = np.zeros((18 * w, 18 * w))
    for span, h, p in terms:
        for k, e in enumerate(range(2)[span]):
            columns = (ids[e, :, None] * w + np.arange(w)).ravel()
            for phase in p[k] if p.ndim == 5 else p:
                for a, y in enumerate(phase):
                    T = np.einsum("ij,ab->aijb", np.eye(12), y).reshape(36, -1)
                    dense[np.ix_(columns, columns)] += T.T @ h[k, 0 if constant else a] @ T
    dense[:, 4] -= dense[:, 7]
    dense[4, :] -= dense[7, :]
    compact = families.assemble(terms, ids, w, fixed, diagonal=0.0, ties=ties, compact=True)
    free = np.delete(np.arange(len(dense)), fixed)
    assert compact.flags.f_contiguous
    assert len(compact) == 12 * w - 1
    rows, cols = np.nonzero(dense[np.ix_(free, free)])
    assert np.max(abs(rows - cols)) < len(compact)
    np.testing.assert_allclose(compact, lower(dense[np.ix_(free, free)], len(compact)), atol=2e-12)
    dense[fixed, :] = 0
    dense[:, fixed] = 0
    dense[fixed, fixed] = 1.0
    ab = families.assemble(terms, ids, w, fixed, diagonal=1.0, ties=ties)
    np.testing.assert_allclose(ab, lower(dense, 12 * w), atol=2e-12)


@pytest.mark.parametrize("width", [1, 2, 5, 13, 32])
def test_band_inertia_in_a_clear_gap(width):
    from tensyl.shells.solve.inertia import negative_count

    rng = np.random.default_rng(48)
    size = 32
    diagonal = np.geomspace(1e-6, 1e6, size)
    a = rng.normal(size=(size, size))
    a = np.tril(a) - np.tril(a, -width)
    a = (a + a.T) * np.sqrt(diagonal[:, None] * diagonal)
    actual = negative_count(lower(a, width), diagonal)
    expected = np.count_nonzero(np.linalg.eigvalsh(a / np.sqrt(diagonal[:, None] * diagonal)) < 0)
    assert actual == expected
    elastic = np.eye(size)
    if width > 1:
        off = np.diag(np.full(size - 1, 0.3), 1)
        elastic += off + off.T
    elastic *= np.sqrt(diagonal[:, None] * diagonal)
    assert negative_count(lower(a, width), lower(elastic, width)) == expected
    with pytest.raises(ArithmeticError, match="Indeterminate"):
        negative_count(np.zeros((width, size)), diagonal)


def test_incremental_work_after_retained_coordinates_respond():
    from tensyl.shells.solve.correction import incremental

    rng = np.random.default_rng(732)
    T = rng.normal(size=(40, 40))
    K = T.T @ T + np.eye(40)
    rhs = rng.normal(size=(40, 4))
    split = 25
    A, B, D = K[:split, :split], K[:split, split:], K[split:, split:]
    r0, r1 = rhs[:split], rhs[split:]
    step = incremental(A, B, D, r0, r1)
    direct = np.linalg.solve(K, rhs)
    np.testing.assert_allclose(np.vstack([step.retained, step.added]), direct, atol=1e-13)
    expected = (rhs * direct).sum(axis=0) - (r0 * np.linalg.solve(A, r0)).sum(axis=0)
    np.testing.assert_allclose(step.work, expected, rtol=1e-12)
    with pytest.raises(ArithmeticError, match="positive definite"):
        incremental(A, B, np.zeros_like(D), r0, r1)
