"""Coordinate recovery and repeated static roots on the physical tangent."""

import numpy as np
import pytest

pytest.importorskip("numba")


def test_left_inverse_nonorthogonal():
    from scipy.sparse import csc_matrix

    from tensyl.shells.system.spans import reduce_field

    T = csc_matrix([[1.0, 2.0], [2.0, 1.0], [1.0, 1.0]])
    np.testing.assert_allclose(reduce_field(T, T @ [3.0, 4.0]), [3.0, 4.0])


def test_repeated_static_root_and_close_miss():
    from scipy.sparse import csc_matrix

    from tensyl.shells.analysis.spectrum import static_candidates

    def tangent(x, g):
        return csc_matrix([[x, -g], [g, x]])

    hit = static_candidates(tangent(1, 0), tangent(-1, 0))
    assert len(hit) == 1 and hit[0]["dimension"] == 2
    assert hit[0]["fraction"] == pytest.approx(0.5)
    assert max(hit[0]["left"], hit[0]["right"]) < 1e-12
    assert not static_candidates(tangent(1, 0.01), tangent(-1, 0.01))
    assert not static_candidates(tangent(1, 0), csc_matrix([[1.0, 4.0], [0.0, 1.0]]))
