"""Measure the fast blade specialization against the full section workflow."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts
from tensyl.walls.sweep import _matrix

GRID = ts.Orthogrid(
    skin_thickness=0.2,
    total_height=2.8,
    stringers=ts.Ribs(width=0.35, pitch=8.7),
    rings=ts.Ribs(width=0.28, pitch=18.0),
    material=ts.IsotropicMaterial(E=10.6e6, nu=0.33, density=0.102),
    side="inward",
)


@pytest.mark.parametrize("side", ["inward", "outward"])
def test_random_population_checks_every_stiffness_and_mass(side):
    rng = np.random.default_rng(200)
    study = ts.OrthogridSweep(
        replace(GRID, side=side),
        skin_thickness=rng.uniform(0.12, 0.30, 55),
        total_height=rng.uniform(1.0, 4.0, 55),
        stringer_width=rng.uniform(0.1, 0.4, 55),
        ring_width=rng.uniform(0.12, 0.35, 55),
        stringer_pitch=rng.uniform(3.0, 12.0, 55),
        ring_pitch=rng.uniform(8.0, 24.0, 55),
    )
    data = study.columns()
    assert data["valid"].all()
    matrix = _matrix(data)
    for i in data["candidate"]:
        s = ts.prepare(study.design(i))
        # A rotated 90-degree beam leaves cos(pi/2) roundoff in zero terms.
        np.testing.assert_allclose(matrix[i], s.abd, rtol=3.0e-14, atol=5.0e-9)
        assert s.As is not None
        np.testing.assert_allclose([data["As11"][i], data["As22"][i]], np.diag(s.As), rtol=2.0e-15)
        assert s.areal_mass == pytest.approx(data["areal_mass"][i], rel=1.0e-14)


@pytest.mark.parametrize("free", [False, True])
def test_every_load_on_every_candidate(free):
    t = np.array([0.2, 0.3, 0.4])
    study = ts.OrthogridSweep(GRID, skin_thickness=t[:, None], total_height=[1.0, 2.0, 0.35, 3.0])
    t[:] = 0  # the population owns copies
    assert study.shape == (3, 4)
    assert len(study) == 12
    loads = np.array([[-1000.0, 230.0, -45.0], [200.0, -32.0, 12.0]])
    controls = {"moment": [2.0, -4.0, 3.0]} if free else {"curvature": [0.002, -0.001, 0.003]}
    response = study.solve(membrane_force=loads, **controls, size=5)
    assert response.strain.shape == (3, 4, 2, 3)
    assert response.axial_force.shape == (3, 4, 2, 2)
    for row in range(len(study)):
        index = divmod(row, 4)
        if index == (2, 2):
            assert not response.valid[index]
            assert np.isnan(response.axial_force[index]).all()
            assert response.diagnostic[index] == "total_height_must_exceed_skin"
            continue
        reference = ts.prepare(study.design(row)).solve(membrane_force=loads, **controls)
        for name in ("strain", "moment", "curvature"):
            np.testing.assert_allclose(
                getattr(response, name)[index], getattr(reference, name), atol=1.0e-10, rtol=1.0e-11
            )
        np.testing.assert_allclose(
            reference.recover().axial_force, response.axial_force[index], atol=1.0e-9, rtol=1.0e-11
        )


def test_invalid_candidates_stay_in_place_across_chunks():
    study = ts.OrthogridSweep(
        GRID,
        skin_thickness=[0.2, -0.1, 0.2, np.nan, 0.23],
        stringer_width=[0.35, 0.35, 9.0, 0.35, 0.35],
    )
    batches = list(study.chunks("areal_mass", "A11", size=2))
    assert [len(batch["valid"]) for batch in batches] == [2, 2, 1]
    data = study.columns("areal_mass", "A11")
    assert "D11" not in data
    np.testing.assert_array_equal(data["candidate"], np.arange(5))
    np.testing.assert_array_equal(data["valid"], [True, False, False, False, True])
    assert list(data["diagnostic"]) == [
        "",
        "skin_thickness_nonpositive",
        "stringer_width_must_be_below_pitch",
        "skin_thickness_nonfinite",
        "",
    ]
    for name in data:
        np.testing.assert_array_equal(data[name], np.concatenate([b[name] for b in batches]))
    assert np.isnan(data["A11"][1:4]).all()
    with pytest.raises(IndexError):
        study.design(-1)
    with pytest.raises(ValueError, match="Unknown metrics"):
        study.columns("D33")
    with pytest.raises(ValueError, match="size"):
        next(study.chunks(size=0))


def test_zero_one_and_unavailable_density():
    wall = replace(GRID, material=replace(GRID.material, density=None))
    single = ts.OrthogridSweep(wall)
    assert single.design(0) == wall and len(single) == 1
    assert np.isnan(single.columns("areal_mass")["areal_mass"]).all()
    assert single.solve(membrane_force=[-1, 0, 0], moment=[0, 0, 0]).axial_force.shape == (2,)
    empty = ts.OrthogridSweep(wall, skin_thickness=[])
    assert empty.columns()["candidate"].size == 0
    assert empty.solve(membrane_force=[-1, 0, 0], moment=[0, 0, 0]).curvature.shape == (0, 3)
    with pytest.raises(ValueError, match="broadcast"):
        ts.OrthogridSweep(GRID, total_height=[1, 2], skin_thickness=[0.1, 0.2, 0.3])
    with pytest.raises(ValueError, match="exactly one"):
        single.solve(membrane_force=[1, 0, 0])
