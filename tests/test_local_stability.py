"""Independent plate limit, dense reference and mode symmetries."""

import runpy
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("scipy")
PI = np.pi
ZERO = [0.0, 0.0, 0.0]


@pytest.fixture(scope="module")
def section():
    wall = ts.Orthogrid(
        skin_thickness=0.197,
        total_height=2.803,
        stringers=ts.Ribs(width=0.35, pitch=8.7),
        rings=ts.Ribs(width=0.35, pitch=18.0),
        material=ts.IsotropicMaterial(10.6e6, 0.33),
        side="inward",
    )
    return ts.prepare(wall, model="periodic", spans=(9, 5, 3))


def direction(section, scale=1.0, sign=1.0):
    return section.solve(
        membrane_force=np.array([-1000.0, -50.0, sign * 700.0]) * scale, curvature=ZERO
    )


def test_plate_gradient_energy_against_simply_supported_square():
    from scipy.linalg import eigh

    from tensyl.periodic._plates import Axis, Plate

    nu = 0.27
    t = 0.01
    # Unit E and unit length. A simply supported square under compression
    # has Ncr = 4 pi^2 D from the double sine (1, 1) eigenfunction.
    axis = Axis(0.0, 1.0, 8)
    p = Plate(axis, axis, (0, 1, 2), t, ts.IsotropicMaterial(1.0, nu).plane_stress_stiffness())
    idx = np.arange(p.size // 3).reshape(axis.n, axis.n)[1:-1, 1:-1].ravel() + 2 * p.size // 3
    q = -p.trial()[:, 0] + nu * p.trial()[:, 1]
    K = p.K[idx][:, idx].toarray()
    W = -p.geometric(q)[idx][:, idx].toarray()
    observed = t / eigh(W, K, eigvals_only=True)[-1]
    D = t**3 / (12 * (1 - nu**2))
    # Cubic interpolation of the two half-sines on eight spans.
    assert observed == pytest.approx(4 * PI**2 * D, rel=6.0e-5)


def test_complex_phases_and_reflection(section):
    samples = ts.phase_grid()
    assert samples.shape == (10, 2)
    local = section.prepare_local(support="grid_lines", phases=samples)
    r = local.solve(direction(section))
    assert r.mode is not None
    assert r.factor == pytest.approx(6.2697067, rel=5e-7)
    np.testing.assert_allclose(r.mode.phase, [PI / 2, PI / 2])
    assert r.mode.residual < 1e-8
    assert sum(r.mode.energy_fractions.values()) == pytest.approx(1.0)
    assert 0.84 < r.mode.energy_fractions["skin"] < 0.89
    corner = np.all(np.isclose(np.sin(samples), 0.0), axis=1)
    assert min(r.factors[corner]) > 1.06 * r.factor
    reflected = local.solve(direction(section, sign=-1.0))
    assert reflected.mode is not None
    np.testing.assert_allclose(reflected.mode.phase, [PI / 2, -PI / 2])
    assert reflected.factor == pytest.approx(r.factor, rel=1e-9)
    # Conjugate phase gives the same real displacement with opposite angle.
    repeat = section.prepare_local(support="grid_lines", phases=-samples).solve(direction(section))
    np.testing.assert_allclose(repeat.factors, r.factors, rtol=1e-9)
    points = r.neighborhood(step=PI / 8)
    np.testing.assert_allclose(points[4], r.mode.phase)
    assert points.shape == (9, 2)


def test_null_space_reference_and_reconstruction(section):
    from scipy.linalg import eigh, null_space

    from tensyl.periodic.stability import geometric

    phase = (0.41 * PI, -0.26 * PI)
    inc = direction(section)
    r = section.prepare_local(support="grid_lines", phases=phase).solve(inc)
    cell = section._periodic
    # Independent SVD basis for all boundary equations, with no pivot
    # elimination or iterative eigensolver.
    C = cell.constraints(phase, held=True)
    Z = null_space(C.toarray())
    A = Z.conj().T @ (cell.K @ Z)
    W = -Z.conj().T @ (geometric(cell, inc._mechanical()) @ Z)
    assert r.factor == pytest.approx(1.0 / eigh(W, A, eigvals_only=True)[-1], rel=2e-9)
    mode = r.mode
    assert mode is not None
    for angle in (0.0, PI / 2):
        y = np.linspace(0.0, 8.7, 25)
        seam = mode.at("skin", a=18.0, b=y, angle=angle)
        neighbor = mode.at("skin", a=0.0, b=y, tile=(1, 0), angle=angle)
        np.testing.assert_allclose(seam, neighbor, atol=1e-10)
        np.testing.assert_allclose(seam[:, 2], 0.0, atol=1e-10)
        z = np.linspace(0.197 / 2, 2.803 - 0.197 / 2, 6)
        np.testing.assert_allclose(
            mode.at("stringer", a=0.0, b=z, angle=angle),
            mode.at("ring", a=0.0, b=z, angle=angle),
            atol=1e-10,
        )


def test_fixed_preload_and_support_are_part_of_the_problem(section):
    phase = [PI / 2, PI / 2]
    inc = direction(section)
    first = section.prepare_local(support="grid_lines", phases=phase).solve(inc)
    restart = section.prepare_local(support="grid_lines", phases=phase, preload=inc).solve(inc)
    assert restart.factor == pytest.approx(first.factor - 1, rel=1e-9)
    with pytest.raises(ValueError, match="unstable"):
        section.prepare_local(
            support="grid_lines", phases=phase, preload=direction(section, 7.0)
        ).solve(inc)
    # A sixteen-bay wave can move between the grid lines if those
    # translations are released. A curved finite shell needs a separate check.
    compression = section.solve(membrane_force=[-1000.0, 0.0, 0.0], curvature=ZERO)
    longwave = [PI / 8, 0.0]
    held = section.prepare_local(support="grid_lines", phases=longwave).solve(compression)
    free = section.prepare_local(support="free", phases=longwave).solve(compression)
    assert free.factor < 0.15 * held.factor


def test_search_inputs_and_partial_evidence(section):
    with pytest.raises(ValueError, match="periodic"):
        ts.prepare(section.wall).prepare_local(support="free")
    for n in (-1, 3, True):
        with pytest.raises(ValueError, match="even"):
            ts.phase_grid(n)
    for pairs in ([], [[0, 1, 2]], [[4.0, 0.0]]):
        with pytest.raises(ValueError, match="phase"):
            section.prepare_local(support="grid_lines", phases=pairs)
    search = section.prepare_local(support="grid_lines")
    with pytest.raises(ValueError, match="nonzero"):
        search.solve(direction(section, 0.0))
    with pytest.raises(ValueError, match="exact"):
        search.solve(direction(ts.prepare(section.wall)))
    with pytest.raises(ValueError, match="single"):
        search.solve(direction(section, np.ones((2, 1))))


def test_local_handbook():
    runpy.run_path(
        str(Path(__file__).resolve().parents[1] / "docs/examples/scripts/local_modes.py"),
        run_name="__main__",
    )
