"""Cyclic action against unrestricted matrices including asymmetric perturbations."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tensyl.shells.analysis.cyclic import CyclicTangent, blocks
from tensyl.shells.analysis.matrix_free import CoupledStability, CoupledTangent
from tensyl.shells.element import harmonics
from tensyl.shells.system import action as tangent_action
from tensyl.shells.system import families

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


@pytest.mark.parametrize("force, positive", [(-9e6, True), (-13e6, False)])
def test_joint_arc_and_lands_before_and_after_a_loss(force, positive, monkeypatch):
    def plate(t):
        return ts.prepare(ts.Skin(material=ts.IsotropicMaterial(70e9, 0.0), thickness=t))

    parts = {
        name: ts.Shell(surface=ts.Cylinder(1.0, 1.5), section=plate(t), elements=3)
        for name, t in (("aft", 0.006), ("front", 0.009))
    }
    base = ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    land = ts.Land(section=plate(0.009), count=3, width=0.2, angle=-0.13)
    arcs = ts.Pattern(count=3, span=0.35, angle=0.17)
    load = ts.RingLoad(at=ts.Joint("aft", "front"), pattern=arcs, cosine=(120, 10, 5))
    model = base.with_regions({"aft": (land,)}).fourier(orders=(0, 3), loads=[load])
    state = model.solve(ts.Case(name="compression", axial_force=force, caps=True), loads=[load])
    full = CoupledTangent(state, range(9), angles=27)
    cyclic = CyclicTangent(state, range(9), angles=9)
    # Widening the trial basis reveals both an asymmetric loss and
    # an equilibrium error. These ratios test the same discrete tangent.
    assert state.positive_definite and full.equilibrium_residual > 1e-3
    assert cyclic.equilibrium_residual == pytest.approx(full.equilibrium_residual, abs=1e-10)
    direct = full.minimum(tolerance=1e-8, near=None)
    assert direct.bound is not None and direct.bound < direct.ratio
    assert (direct.ratio > 0) is positive and direct.dominant_order == 8
    assert full.positive() is positive and cyclic.positive() is positive
    assert all(op.products == 0 for op in cyclic.operators.values())
    split = cyclic.minimum(tolerance=1e-8, near=None)
    assert split.bound is not None and split.bound < split.ratio
    assert split.ratio == pytest.approx(direct.ratio, abs=1e-7)
    ratios = dict(cyclic.family_ratios)
    # A cache folded onto one equilibrium sector is valid for
    # products but the unrestricted band needs the full angular grid.
    full.prepare()
    assert full.minimum(near=direct).ratio == pytest.approx(direct.ratio, abs=1e-7)
    monkeypatch.setattr(families, "band_bytes", lambda *a, **kw: 1024**3 + 1)
    assert full.positive() is None and cyclic.positive() is None
    for op in (full, cyclic):
        iterative = op.minimum(tolerance=1e-8)
        assert iterative.bound is None
        assert iterative.ratio == pytest.approx(direct.ratio, abs=1e-7)
        assert iterative.residual < 1e-7
    assert dict(cyclic.family_ratios) == pytest.approx(ratios, abs=1e-7)


def test_sparse_enriched_trial_keeps_an_alternating_edge_mode():
    shell = ts.Shell(surface=ts.Cylinder(1.0, 2.0), section=SKIN, elements=3)
    base = ts.Assembly({"b": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    land = ts.Land(section=LAND, width=0.10, count=4, angle=0.12)
    model = base.with_regions({"b": (land,)}).fourier(orders=(0, 4), enrichment="fixed")
    orders = (0, 1, 4)
    state = model.solve(ts.Case(name="compression", axial_force=-2e6))
    report = state.cyclic_stability(orders=orders)
    split = CyclicTangent(state, orders)
    full = CoupledTangent(state, orders, angles=4 * report.angles)
    assert sum(op.metric.size for op in split.operators.values()) == full.metric.size
    assert report.governing.ratio == pytest.approx(full.minimum().ratio, abs=1e-7)
    # No order two was requested. The edge columns still admit an
    # alternating mode. Its zero constant slot cannot identify its phase.
    assert report.table()["orders"].to_list() == [[0, 4], [1], []]
    edge = report.modes[2]
    assert edge.edge_fraction == 1.0
    assert edge.dominant_order is None
    assert report.table()["dominant_order"].to_list() == [4, 1, None]
    np.testing.assert_allclose(edge.at(np.pi / 2), -edge.at(0.0), atol=1e-10)
    assert split.work(edge) == pytest.approx(edge.ratio, abs=1e-10)


def test_loss_in_edge_functions_has_no_dominant_fourier_order(tmp_path):
    from tests.test_inspection import payload

    shell = ts.Shell(surface=ts.Cylinder(1.0, 24.0), section=SKIN, elements=4)
    base = ts.Assembly({"b": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    land = ts.Land(section=LAND, width=0.10, count=6, angle=0.12)
    landed = base.with_regions({"b": (land,)})
    model = landed.fourier(orders=(0, 6), enrichment="fixed")
    case = ts.Case(name="compression", axial_force=-8e6)
    orders = (0, 1, 6)
    path = model.trace(case, step=0.25, steps=5).buckling(orders=orders, cyclic=True, rtol=0.02)
    assert path.status == "bracketed" and path.order is None
    assert isinstance(path.modes[0], CoupledStability)
    assert path.modes[0].edge_fraction == 1.0
    scan = landed.buckling(
        case, intervals=2, orders=orders, accuracy=ts.Accuracy(enrichment="fixed"), rtol=0.02
    )
    assert scan.upper_check is not None and scan.upper_check.edge_fraction == 1.0
    assert scan.upper_check.dominant_order is None
    assert next(s for s in scan.samples if s.factor == scan.upper).dominant_order is None
    views = payload(ts.write_html(tmp_path / "edge.html", path, scan, units="SI"))["views"]
    assert [v["order"] for v in views] == [None, None]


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
    path = model.trace(vacuum, preload_loads=[force], step=0.25, steps=8)
    first = path.buckling(orders=range(11), cyclic=True, rtol=0.003)
    assert first.status == "bracketed" and first.order == 3
    assert first.factor == pytest.approx(scan.factor, rel=0.003)
    assert first.work[0][0] > 0 > first.work[0][1]
    for result in (scan, first):
        signs = [s.sign for s in result._history if s.sign is not None]
        assert len(signs) == result.sample_count
        deferred = [s._replay for s in signs if s._replay is not None]
        assert deferred and all(state._tangent is None for _, state, *_ in deferred)
        for sample in result.samples:
            phases = dict(sample.family_ratios)
            assert list(phases) == [0, 1]
            assert sample.ratio == min(phases.values())
        assert all(s._replay is None for s in signs)
    assert scan.upper_state is not None and first.after is not None
    assert scan.lower_state.solver == scan.upper_state.solver == "direct"
    assert first.before.solution().solver == first.after.solution().solver == "direct"
    coarse = run(base.fourier(orders=(0, 2)), True)
    assert coarse.status == "unresolved_equilibrium" and coarse.factor is None
    assert max(p.equilibrium_residual for p in coarse.samples) > 0.1
