"""Bounds on a fixed phase set and direct rechecks of selected load directions."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("scipy")


@pytest.fixture(scope="module")
def section():
    wall = ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.027,
        stringers=ts.Ribs(width=0.002, pitch=0.100),
        rings=ts.Ribs(width=0.002, pitch=0.15),
        material=ts.IsotropicMaterial(70e9, 0.33, alpha=2e-5),
        side="inward",
    )
    return ts.prepare(wall, model="periodic", spans=(7, 4, 2), stringer_pressure_share=0.5)


def test_case_axes_chunking_and_variational_bound(section):
    local = section.prepare_local(support="grid_lines", phases=[[0, 0], [1.0, -2.0], [np.pi, 0.0]])
    reduced = local.reduce(modes=4)
    assert max(reduced.ranks) <= 20
    states = section.solve(
        membrane_force=[[-1e5, -5e3, 7e4], [-1e4, -8e4, 2e4], [-1e5, 1e4, -2.5e4]],
        curvature=[[[-0.003, 0, 0]], [[0, 0.002, 0]]],
        bay_pressure=[[2e4], [-5e4]],
        delta_temperature=20.0,
    )
    assert states.shape == (2, 3)
    np.testing.assert_array_equal(states[..., 1].strain, states.strain[:, 1])
    screen = reduced.screen(states, chunk_size=2)
    assert not screen.factors.flags.writeable
    np.testing.assert_allclose(screen.factors, reduced.screen(states).factors, rtol=1e-11)
    for idx in np.ndindex(states.shape):
        audit = screen.audit(idx)
        excess = audit.relative_excess
        assert excess is not None and -1e-9 <= excess < 0.01
        assert audit.residual is not None and audit.residual > 0.0
        assert audit.direct.mode is not None
        assert audit.direct.mode.residual < 1.0e-6
    with pytest.raises(ValueError, match="single"):
        screen.audit(0)


def test_training_snapshots_preload_and_missed_mode(section):
    states = section.solve(
        membrane_force=[[-1e5, 0, 0], [0, -1e5, 0], [-1e5, 0, 0]], curvature=[0, 0, 0]
    )
    local = section.prepare_local(
        preload=states[0], support="grid_lines", phases=[[0.7, -2.0]], cache_phases=0
    )
    tiny = local.reduce(states[0], modes=1)
    train = tiny.screen(states[0]).audit()
    assert train.relative_excess == pytest.approx(0.0, abs=1e-9)
    assert train.residual is not None and train.residual < 1e-7
    missed = tiny.screen(states[1]).audit()
    assert missed.relative_excess is not None and missed.relative_excess > 0.05
    # Adding the missed state restores the eigenvalue. Duplicate
    # training rows have no effect on the dimension of the search space.
    improved = local.reduce(states, modes=1)
    assert improved.ranks == (2,)
    check = improved.screen(states[1]).audit()
    assert check.relative_excess == pytest.approx(0.0, abs=1e-9)
    assert check.residual is not None and check.residual < 1e-7


def test_state_identity_and_missing_positive_root(section):
    local = section.prepare_local(support="grid_lines", phases=[np.pi, np.pi])
    zero = section.evaluate(strain=[0, 0, 0], curvature=[0, 0, 0])
    with pytest.raises(ValueError, match="nonzero"):
        local.reduce(zero)
    with pytest.raises(ValueError, match="positive integer"):
        local.reduce(modes=0)
    state = section.solve(membrane_force=[-1e5, 0, 0], curvature=[0, 0, 0])
    reduced = local.reduce(state, modes=1)
    tension = section.solve(membrane_force=[1e5, 0, 0], curvature=[0, 0, 0])
    empty = reduced.screen(tension)
    assert np.isinf(empty.factors) and empty.phase_indices == -1
    other = ts.prepare(section.wall).solve(membrane_force=[-1e5, 0, 0], curvature=[0, 0, 0])
    with pytest.raises(ValueError, match="section"):
        reduced.screen(other)


def test_station_indexing_preserves_shell_metadata(section):
    pytest.importorskip("jax")
    assembly = ts.Assembly(
        {"panel": ts.Shell(surface=ts.Cylinder(2.0, 5.0), section=section, elements=16)}
    )
    model = assembly.prepare(start=ts.Edge(), end=ts.Edge())
    solution = model.solve(ts.Case(name="pressure", pressure=10_000.0, caps=True))
    a = solution.at("panel", u=[[0.1, 0.4], [0.5, 0.7]])
    b = a[1, 0]
    assert b.part == "panel" and b.u == 0.5 and b.bay_pressure == 1e4 and b.shape == ()
    np.testing.assert_allclose(b.displacement, solution.at("panel", u=0.5).displacement)
    assert b.section is section
