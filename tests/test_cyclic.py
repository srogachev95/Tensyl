"""Cyclic action against unrestricted matrices including asymmetric perturbations."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
from tensyl.shells.analysis.cyclic import blocks
from tensyl.shells.analysis.matrix_free import CoupledTangent
from tensyl.shells.element import harmonics
from tensyl.shells.system import action as tangent_action

METAL = ts.IsotropicMaterial(70e9, 0.3, density=2700)
SKIN = ts.prepare(ts.Skin(material=METAL, thickness=0.006))
LAND = ts.prepare(ts.Skin(material=METAL, thickness=0.009, offset=-0.0015))


def conical():
    parts = {
        "a": ts.Shell(surface=ts.ConicalFrustum(1, 1.5, 2), section=SKIN, elements=3),
        "b": ts.Shell(surface=ts.ConicalFrustum(1.5, 1.75, 1), section=LAND, elements=3),
    }
    base = ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    land = ts.Land(section=LAND, width=0.10, count=8, angle=0.12)
    model = base.with_regions({"a": (land,)}).fourier(orders=(0, 4, 8))
    load = ts.RingLoad(order=4, at=ts.Joint("a", "b"), cosine=(5e3, 200, 600), sine=(100, 7e3, 180))
    case = ts.Case(name="cone", pressure=55000, pressure_gradient=-5000, caps=True)
    return model.solve(case, loads=[load])


def expand(op, full, x):
    """Embed only the family's unconstrained vectors, without rotating a basis."""
    cols = harmonics.columns(op.orders, full.orders)
    q = np.zeros(full.metric.raw)
    y = np.zeros(op.metric.raw)
    y[op.metric.free] = x
    q[:, cols] = y
    return q[full.metric.free]


def compare(s, orders, points, *, uncached):
    rng = np.random.default_rng(342)
    full = CoupledTangent(s, orders, s.model.repeats * points)
    n = 0
    for k, op in blocks(s, orders, points):
        n += op.metric.size
        v = rng.normal(size=op.metric.size)
        expected = full @ expand(op, full, v)
        result = expand(op, full, op @ v)
        # Relative vector norm also bounds leakage to other sector phases.
        assert np.linalg.norm(result - expected) < 2e-10 * np.linalg.norm(expected)
        if k and not uncached:
            assert isinstance(op.main, tangent_action.Term)
        assert op.equilibrium_residual == pytest.approx(
            full.equilibrium_residual, rel=1e-8, abs=1e-10
        )
    assert n == full.metric.size


@pytest.mark.parametrize("uncached", [False, True])
def test_cone_two_lands_per_sector_joints_and_nonuniform_quadrature(uncached, monkeypatch):
    if uncached:
        monkeypatch.setattr(tangent_action, "_MAX_BYTES", 0)
    compare(conical(), tuple(range(12)), 14, uncached=uncached)


def test_spherical_poles_odd_sector_count_and_sparse_trial_orders():
    model = ts.Assembly({"s": ts.Shell(surface=ts.Sphere(1.0), section=SKIN, elements=8)}).prepare()
    land = ts.Land(section=LAND, count=5, span=0.13)
    s = (
        model.with_regions({"s": (land,)})
        .fourier(orders=(0, 5))
        .solve(ts.Case(name="sphere", pressure=30000))
    )
    compare(s, (0, 1, 2, 3, 5, 6, 8, 10, 11), 10, uncached=False)


def test_governing_phase_can_break_the_repeat_and_matches_full_operator():
    shell = ts.Shell(surface=ts.Cylinder(1.0, 3.0), section=SKIN, elements=12)
    tube = ts.Assembly({"b": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())
    case = ts.Case(name="pressure", pressure=-70000, caps=True)
    land = ts.Land(count=6, width=0.1, angle=0.04, section=LAND)
    model = tube.with_regions({"b": (land,)}).fourier(orders=(0, 6, 12))
    s = model.solve(case)
    report = s.cyclic_stability(orders=range(16))
    full = s.stability(orders=range(16), angles=6 * report.angles)
    assert report.governing.ratio == pytest.approx(full.ratio, abs=5e-9)
    assert report.governing.dominant_order == full.dominant_order
    assert report.family != 0 and report.modes[0].ratio > report.governing.ratio
    assert report.table()["orders"].to_list() == [
        [0, 6, 12],
        [1, 5, 7, 11, 13],
        [2, 4, 8, 10, 14],
        [3, 9, 15],
    ]
    assert report.table()["governing"].sum() == 1
    assert report.governing.resolution()[0].part == "b"
    theta = 0.13
    signal = np.stack([report.governing.at(theta + 2 * np.pi * j / 6) for j in range(6)])
    np.testing.assert_allclose(signal.sum(axis=0), 0.0, atol=2e-12)
    with pytest.raises(ValueError, match="angles"):
        s.cyclic_stability(orders=range(16), angles=8)
    with pytest.raises(ValueError, match="every equilibrium order"):
        s.cyclic_stability(orders=range(12))
    with pytest.raises(ValueError, match="nonlinear"):
        model.solve(case, geometry="linear").cyclic_stability(orders=range(16))
    with pytest.raises(ValueError, match="rotational"):
        tube.fourier(orders=(0, 1)).solve(case).cyclic_stability(orders=range(16))


def test_pressure_ramp_and_continuation_check_the_same_asymmetric_mode():
    section = ts.prepare(ts.Skin(thickness=0.01, material=ts.IsotropicMaterial(70e9, 0.33)))
    shell = ts.Shell(surface=ts.Cylinder(2, 16), section=section, elements=16)
    base = ts.Assembly({"body": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    vacuum = ts.Case(name="suction", pressure=-12000, caps=True)
    force = ts.RingLoad(order=2, cosine=(0, 1000, 0))
    model = base.fourier(orders=range(0, 9, 2))

    def run(model, cyclic):
        return model.buckling(
            vacuum, cyclic=cyclic, orders=range(11), preload_loads=[force], intervals=2, rtol=0.003
        )

    scan = run(model, True)
    full = run(model, False)
    assert scan.status == full.status == "bracketed"
    assert scan.orders == tuple(range(11))
    assert (scan.lower, scan.upper) == (full.lower, full.upper)
    assert scan.upper_check.dominant_order == full.upper_check.dominant_order == 3
    assert scan.upper_check.orders == (0, 1, 3, 5, 7, 9)
    assert scan.lower_work == pytest.approx(full.lower_work, abs=1e-8)
    for sample in scan.samples:
        phases = dict(sample.family_ratios)
        assert list(phases) == [0, 1]
        assert sample.ratio == min(phases.values())
    path = model.trace(vacuum, preload_loads=[force], step=0.25, steps=8)
    first = path.buckling(orders=range(11), cyclic=True, rtol=0.003)
    assert first.status == "bracketed" and first.order == 3
    assert first.factor == pytest.approx(scan.factor, rel=0.003)
    assert first.work[0][0] > 0 > first.work[0][1]
    coarse = run(base.fourier(orders=(0, 2)), True)
    assert coarse.status == "unresolved_equilibrium" and coarse.factor is None
    assert max(p.equilibrium_residual for p in coarse.samples) > 0.1
