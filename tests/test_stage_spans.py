"""Direct independent virtual work checks on coincident and internal degrees."""

import numpy as np
import pytest

pytest.importorskip("scipy")
from scipy.sparse import csc_matrix

from tensyl.shells.system.spans import Partition, scatter


def test_many_ring_coordinates_check_both_interior_and_schur_sign(monkeypatch):
    from tensyl.shells.system import spans

    def unexpected(*args):
        pytest.fail("A 416-coordinate ring block fits the direct sign check.")

    monkeypatch.setattr(spans, "smallest", unexpected)
    p = Partition((np.array([0]),), np.arange(1, 417))
    a = np.eye(417)
    a[0, 1] = a[1, 0] = 0.5
    assert p.positive(csc_matrix(a))
    a[1, 1] = 0.1
    assert not p.positive(csc_matrix(a))
    a[0, 0], a[1, 1] = -1.0, 1.0
    assert not p.positive(csc_matrix(a))


@pytest.mark.parametrize("order", [0, 1, 6])
def test_three_ends_keep_same_orientation_contributions(order):
    rng = np.random.default_rng(75)
    indices = np.array([[0, 1, 2, 3], [0, 1, 4, 5], [6, 7, 0, 1]])
    p = Partition(tuple(np.arange(i, i + 2) for i in (2, 4, 6)), np.arange(2))
    g = rng.normal(size=(3, 4, 4)) + 1j * order * rng.normal(size=(3, 4, 4))
    blocks = g.conj().transpose(0, 2, 1) @ g + np.eye(4)
    direct = np.zeros((8, 8), complex)
    for rows, k in zip(indices, blocks, strict=True):
        E = np.eye(8)[rows]
        direct += E.T @ k @ E
    rhs = rng.normal(size=8).astype(complex)
    for perm in ([0, 1, 2], [2, 1, 0]):
        a = scatter(indices[perm], blocks[perm], 8)
        np.testing.assert_allclose(a.toarray(), direct, atol=1e-12)
        np.testing.assert_allclose(p.solve(a, rhs), np.linalg.solve(direct, rhs), atol=1e-12)
        assert p.positive(a)


def test_stationary_ring_cannot_hide_interior_buckling():
    p = Partition((np.array([0]),), np.array([1]))
    for x in (0.5, 1.0, 1.5):
        for c in (0.0, 1e-3):
            a = csc_matrix([[1 - x, c], [c, 2.0]])
            assert p.positive(a) == (np.linalg.eigvalsh(a.toarray())[0] > 0)
            if x != 1:
                np.testing.assert_allclose(a @ p.solve(a, np.ones(2)), np.ones(2))
