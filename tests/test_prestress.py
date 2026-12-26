"""Frozen stress is virtual work on the reference, independently of the updated path."""

from dataclasses import replace
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")

from tensyl.shells.analysis.prestress import _Elastic, _Pencil, _spaces
from tensyl.shells.element import harmonics
from tensyl.shells.element.kinematics import measures
from tensyl.shells.system import action as tangent_action
from tensyl.shells.system import families
from tensyl.shells.system.band import multiply

AL = ts.IsotropicMaterial(70e9, 0.0, alpha=23e-6)
SHEET = ts.Wall(ts.Sheet(0.01, AL))
LOAD = ts.Case(name="compression", axial_force=-1e6, caps=True)


def tube(n=12):
    part = ts.Shell(surface=ts.Cylinder(2.0, 4.0), wall=SHEET, elements=n)
    return ts.Assembly({"wall": part}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge(radial=True, circumferential=True, rotation=True)
    )


def test_initial_work_is_integral_of_axial_force_times_squared_slope():
    model = tube()
    linear = model.solve(LOAD, geometry="linear")
    pencil = _Pencil(linear, [0, 2, 4], None)
    rng = np.random.default_rng(985)
    v = rng.normal(size=pencil.shape[0])
    m = model._mesh
    q = pencil.metric.expand(v)
    # N11=F/(2 pi r) is the only initial resultant. The second
    # variation of Green strain 11 is the squared displacement slope.
    slope = np.einsum("eqij,ejk->eqik", m.shape[:, :, 1], q[m.indices])
    mean = np.sum((slope**2) @ np.array([1, 0.5, 0.5, 0.5, 0.5]), axis=-1)
    expected = -LOAD.axial_force / (4 * np.pi) * np.sum(mean * m.weights)
    assert v @ (pencil @ v) == pytest.approx(expected, rel=1e-11)
    with pytest.raises(ValueError, match="linear"):
        model.solve(LOAD).linear_buckling(orders=range(4))
    empty = model.solve(ts.Case(name="zero"), geometry="linear")
    with pytest.raises(ValueError, match="nonzero"):
        empty.linear_buckling(orders=range(3))


def test_compression_scales_and_the_dense_pencil_agrees():
    from scipy.linalg import eigh

    model = tube(n=6)
    state = model.solve(LOAD, geometry="linear")
    orders = [0, 2, 4]
    check = state.linear_buckling(orders=orders, tolerance=1e-8)
    assert check.factor is not None
    pencil = _Pencil(state, orders, None)
    dense = pencil @ np.eye(pencil.shape[0])
    np.testing.assert_allclose(dense, dense.T, atol=1e-14)
    expected = eigh(dense, eigvals_only=True)[-1]
    assert check.factor == pytest.approx(1 / expected, rel=1e-8)
    other = model.fourier(orders=orders).solve(replace(LOAD, axial_force=-2e6), geometry="linear")
    prediction = other.linear_buckling(orders=orders, tolerance=1e-8)
    assert prediction.factor == pytest.approx(0.5 * check.factor, rel=1e-8)
    assert prediction.dominant_order == check.dominant_order
    assert prediction.at([0, 1]).shape == (2, 7, 3)
    assert prediction.resolution()[0].participation == pytest.approx(1.0)
    assert check.equilibrium_residual < 1e-10


def test_initial_pressure_and_joint_stress_work_by_energy_difference():
    metal = replace(AL, nu=0.31)
    parts = {
        name: ts.Shell(
            surface=ts.Cylinder(1.5, 2.0),
            elements=6,
            wall=ts.Wall(ts.Sheet(t, metal)),
        )
        for name, t in (("a", 0.01), ("b", 0.018))
    }
    model = ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    case = ts.Case(name="drawdown", caps=True, pressure=-25000, delta_temperature=2.0)
    linear = model.fourier(orders=range(3)).solve(
        case, loads=[ts.LateralForce(force=12000.0)], geometry="linear"
    )
    pencil = _Pencil(linear, range(3), 13)
    m = model._mesh
    v = np.random.default_rng(375).normal(size=pencil.shape[0])
    q = pencil.metric.expand(v)[m.indices]
    theta = 2 * np.pi * np.arange(13) / 13

    def field(local):
        values = np.einsum("eqijk,ekn->eqijn", m.shape, local)
        return harmonics.fields(values[:, :, None], harmonics.basis((0, 1, 2), theta), np)

    ref = m.reference[:, :, None]
    eta = measures(1.0e-24j * field(linear._local().reshape(q.shape)), ref)[0].imag / 1.0e-24
    forces = (
        np.einsum("eij,eqaj->eqai", m.abd, eta) - case.delta_temperature * m.thermal[:, None, None]
    )

    def work(step):
        raw = (step * q).reshape(len(q), -1)
        assert m.joints is not None
        corrected = m.joints.harmonic(raw, pencil.phi).local.reshape(q.shape)
        change, dv = measures(field(corrected), ref)
        energy = np.sum(forces * change, axis=-1) - case.pressure * dv
        return np.sum(m.weights * np.mean(energy, axis=-1))

    def difference(step):
        return (work(step) + work(-step)) / step**2

    expected = (4 * difference(0.025) - difference(0.05)) / 3
    assert -v @ (pencil @ v) == pytest.approx(expected, rel=1e-7)
    assert pencil.equilibrium_residual < 1e-9


def test_two_thickness_pencil_and_withheld_factor(monkeypatch):
    base = tube(n=6)
    land = ts.Land(
        wall=ts.Wall(ts.Sheet(0.017, replace(AL, nu=0.27)), offset=-0.0035),
        width=0.24,
        count=2,
    )
    model = base.with_regions({"wall": (land,)}).fourier(orders=[0, 2, 4])
    state = model.solve(LOAD, geometry="linear")
    pencil = _Pencil(state, model.orders, None)
    v = np.random.default_rng(981).normal(size=pencil.shape[0])
    physical = pencil.metric.expand(v).ravel()
    elastic = physical @ multiply(state._tangent, physical)
    assert v @ pencil.elastic(v) == pytest.approx(elastic, rel=1e-11)
    check = state.linear_buckling(orders=range(5))
    assert check.factor is not None and check.residual < 1e-5
    unresolved = state.linear_buckling(orders=range(7))
    assert unresolved.equilibrium_residual > 1e-5
    assert state.equilibrium_error(orders=range(7)) == pytest.approx(
        unresolved.equilibrium_residual
    )
    assert unresolved.factor is None and unresolved.status == "unresolved_equilibrium"
    monkeypatch.setattr(tangent_action, "_MAX_BYTES", 0)
    direct = _Pencil(state, model.orders, None)
    assert direct._action is None
    np.testing.assert_allclose(direct @ v, pencil @ v, atol=1e-11)
    np.testing.assert_allclose(direct.elastic(v), pencil.elastic(v), atol=1e-10)


@pytest.mark.parametrize(
    "gauge, load",
    [(0.200, 2585.53), (0.300, 2672.58), (0.325, 2693.05), (0.350, 2710.57), (0.400, 2734.67)],
)
def test_six_land_loads(gauge, load, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    weld = import_module("weld_lands")
    drawing = weld.drawing("inward", design=1, order=48, thickness=gauge)
    model = drawing.base.fourier(orders=drawing.orders, enrichment="fixed")
    solution = model.solve(weld.INCREMENT, geometry="linear")
    mode = solution.linear_buckling(orders=range(49))
    kip = 1000 / mode.reciprocal
    assert kip == pytest.approx(load, abs=0.02)
    assert mode.bound is not None and mode.bound < -mode.reciprocal
    assert mode.orders == tuple(range(49))
    assert mode.status == "predicted"
    assert mode.edge_fraction + sum(mode.energy_fractions) == pytest.approx(1.0)


def _land(count):
    metal = replace(AL, nu=0.27)
    seam = ts.Wall(ts.Sheet(0.014, metal), offset=-0.002)
    return ts.Land(wall=seam, count=count, width=0.2, angle=0.13)


def _compare_full(state, orders):
    """Compare to the old unrestricted LOBPCG search in acreage coordinates."""
    from scipy.sparse.linalg import lobpcg

    full = _Pencil(state, orders, None)
    elastic = _Elastic(full.shape, full.elastic)
    start = np.random.default_rng(1343).normal(size=(full.shape[0], 1))
    values, vectors = lobpcg(full, start, B=elastic, tol=1e-10, maxiter=2400, largest=True)
    reference = vectors[:, 0]
    assert np.linalg.norm(full @ reference - values[0] * full.elastic(reference)) < 1e-9
    result = state.linear_buckling(orders=orders)
    assert result.reciprocal == pytest.approx(values[0], rel=1e-7)
    assert result.bound is not None and result.bound < -result.reciprocal
    assert result.equilibrium_residual == pytest.approx(
        full.equilibrium_residual, rel=1e-8, abs=1e-10
    )
    v = full.metric.reduce(result._amplitude)
    np.testing.assert_allclose(full.metric.expand(v), result._amplitude, atol=1e-11)
    np.testing.assert_allclose(full.metric.fractions(v), result.energy_fractions, atol=1e-9)
    action = full @ v
    assert np.linalg.norm(action - result.reciprocal * full.elastic(v)) < 1e-7 * np.linalg.norm(
        action
    )
    return result


@pytest.mark.parametrize("count", [2, 3, 6])
def test_families_cover_the_full_space(count):
    base = tube(n=5).with_regions({"wall": (_land(count),)})
    model = base.fourier(orders=(0, count))
    state = model.solve(LOAD, geometry="linear")
    _compare_full(state, range(7))


def test_family_solve_with_shell_joints():
    parts = {
        "aft": ts.Shell(
            surface=ts.EllipsoidalHead(radius=2, depth=1, end="start"), wall=SHEET, elements=3
        ),
        "body": ts.Shell(surface=ts.Cylinder(2, 4), wall=SHEET, elements=4),
        "front": ts.Shell(
            surface=ts.EllipsoidalHead(radius=2, depth=1, end="end"), wall=SHEET, elements=3
        ),
    }
    base = ts.Assembly(parts).prepare().with_regions({"body": (_land(3),)})
    case = ts.Case(name="external", pressure=-25_000, delta_temperature=2.0)
    state = base.fourier(orders=(0, 3)).solve(case, geometry="linear")
    mode = _compare_full(state, range(6))
    assert mode._local is not None


def test_large_band_retains_the_unbounded_iteration(monkeypatch):
    base = tube(n=5).with_regions({"wall": (_land(3),)})
    model = base.fourier(orders=(0, 3))
    state = model.solve(LOAD, geometry="linear")
    mode = state.linear_buckling(orders=range(5))
    monkeypatch.setattr(families, "band_bytes", lambda *a, **kw: 1024**3 + 1)
    fallback = state.linear_buckling(orders=range(5))
    assert fallback.bound is None
    assert fallback.reciprocal == pytest.approx(mode.reciprocal, rel=1e-7)


def test_band_budget_includes_both_joints_of_a_single_element():
    parts = {
        name: ts.Shell(surface=ts.Cylinder(2.0, 1.0), wall=SHEET, elements=count)
        for name, count in (("aft", 50), ("bridge", 1), ("front", 51))
    }
    base = ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())
    model = base.with_regions({"bridge": (_land(1),)}).fourier(orders=(0, 1))
    state = model.solve(ts.Case(name="external", pressure=-1000, caps=True), geometry="linear")
    orders = tuple(range(36))
    width = 2 * len(orders) - 1
    # Independent slopes at both joints span 15 slots. Even after
    # eliminating eight clamped coordinates, the three bands exceed 1 GiB.
    assert model.base._mesh.size == 622 and model.base._band.width == 15
    assert families.band_bytes(622, width, span=14) < 1024**3
    assert families.band_bytes(622 - 8, width, span=15) > 1024**3
    assert _spaces(state, orders, None) is None


def test_moving_land_edges_on_an_enriched_frustum(monkeypatch):
    cone = ts.Shell(surface=ts.ConicalFrustum(1.0, 2.0, 3.0), wall=SHEET, elements=4)
    base = ts.Assembly({"wall": cone}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge(radial=True, circumferential=True, rotation=True)
    )
    model = base.with_regions({"wall": (_land(6),)}).fourier(orders=(0, 6), enrichment="fixed")
    state = model.solve(LOAD, geometry="linear")
    mode = state.linear_buckling(orders=range(7))
    # tests/reference_taper.py uses the frozen JAX point derivatives
    # and 18 Gauss points per smooth interval in an unrestricted solve.
    assert mode.reciprocal == pytest.approx(0.03671740246468658, rel=1e-7)
    assert mode.bound is not None and mode.bound < -mode.reciprocal
    assert mode.dominant_order == 3 and mode.status == "predicted"
    full = _Pencil(state, mode.orders, mode.angles)
    assert full.equilibrium_residual < 1e-8
    assert mode.equilibrium_residual == pytest.approx(full.equilibrium_residual, abs=1e-12)
    v = full.metric.reduce(mode._amplitude)
    # The last two elements have fewer active angles. Their zero
    # padding comes after all six sectors, so it cannot be folded.
    (strip,) = full._projection.strips
    assert np.ptp(np.count_nonzero(strip.weights, axis=-1)) > 0
    assert full._action is None and full._corrections[0][2] is None
    geometric, elastic = full @ v, full.elastic(v)
    assert np.linalg.norm(geometric - mode.reciprocal * elastic) < 1e-7 * np.linalg.norm(geometric)
    # Cache one action at a time. Both must agree with the point products.
    monkeypatch.setattr(tangent_action, "_MAX_BYTES", 256 * 1024**2)
    full._action = tangent_action.prepare(
        full._projection, full.local, full.args, full._temperature, full._copies, geometric=True
    )
    assert full._action is not None
    assert np.linalg.norm(full @ v - geometric) < 1e-9 * np.linalg.norm(geometric)
    full._action = None
    full._corrections = tangent_action.elastic_strips(
        full._projection, full.local, copies=full._copies
    )
    assert full._corrections[0][2] is not None
    assert np.linalg.norm(full.elastic(v) - elastic) < 1e-9 * np.linalg.norm(elastic)


@pytest.mark.parametrize("change", ["taper", "rotated", "refined", "one different", "narrow"])
def test_edge_cache_preserves_jets_reactions_and_both_actions(change, monkeypatch):
    from tensyl.shells.system.angular import AngularCache

    base = tube(n=3)
    strip = _land(6)
    if change == "taper":
        cone = ts.Shell(surface=ts.ConicalFrustum(1, 2, 3), wall=SHEET, elements=4)
        base = ts.Assembly({"wall": cone}).prepare(start=base.start, end=base.end)
    if change == "refined":
        base = base.refine()
    if change == "rotated":
        strip = replace(strip, angle=0.003)
    lands = (strip,)
    step = 6
    if change == "one different":
        step = 1
        lands = tuple(
            replace(
                strip,
                count=1,
                name=f"seam{i}",
                angle=i * strip.period,
                width=0.19 if i == 2 else strip.width,
            )
            for i in range(6)
        )
    if change == "narrow":
        step = 1
        lands = (replace(strip, count=1, width=0.025),)
    base = base.with_regions({"wall": lands})
    orders = (0, step, 2 * step)

    def prepare():
        return base.fourier(orders, enrichment="fixed").solve(LOAD, geometry="linear")

    def readings(state, budget):
        monkeypatch.setattr(tangent_action, "_MAX_BYTES", budget)
        pencil = _Pencil(state, orders, None)
        assert (pencil._action is not None) == bool(budget)
        x, y = np.random.default_rng(173).normal(size=(2, pencil.shape[0]))
        a = state.model.space.at(np.linspace(-0.04, 6.0, 87))
        field = a @ state.q.reshape(-1, state.model.width).T
        k, g = pencil.elastic(x), pencil @ x
        work = np.array([y @ k, y @ g])
        np.testing.assert_allclose(work, [x @ pencil.elastic(y), x @ (pencil @ y)], rtol=1e-8)
        return field, state.reactions, k, g, work

    direct = readings(prepare(), 0)
    with AngularCache().activate():
        first = prepare()
        cached = prepare()
        assert first.model.space is cached.model.space
        got = readings(cached, 256 * 1024**2)
    for a, b in zip(direct, got, strict=True):
        np.testing.assert_allclose(a, b, rtol=2e-9, atol=1e-11)
