"""Check a complete edge between nodes, including the nonlinear constraint work."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")

from scipy.interpolate import CubicHermiteSpline
from scipy.special import roots_legendre

from tensyl.shells.element.bond import lift, traces
from tensyl.shells.element.energy import hessian
from tensyl.shells.element.kinematics import measures

R = 1.7
W = 0.28
L = 1.12


def random_data():
    return np.random.default_rng(90).normal(scale=0.08, size=(3, 4, 8))


@pytest.mark.parametrize("side", [-1, 1])
def test_normals_between_nodes_on_both_edges(side, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    study = import_module("benchmarks.wavelet.integration")
    base = study.drawing(study.Case(elements=2), angle=0.217)
    model = base.fourier((0, 6, 12), enrichment=study.Fit())
    strip = next(i for i in model.space.intervals if i.owner.endswith(":stock"))
    theta = strip.start if side == 1 else strip.start + strip.length
    panel, stock = [model.space.at(theta, side=k) for k in ("left", "right")][::side]
    q = np.random.default_rng(38).normal(size=(3, 18, model.width))
    q[:, 2::6, -model.space.released :] = 0
    q[:, 3::6, -model.space.released :] = 0
    q *= 0.025 / np.maximum(1.0, np.maximum(abs(panel[:2]), abs(stock[:2])).max(axis=0))
    last = None
    for i, length in enumerate((L, 0.77)):
        local = q[:, 6 * i : 6 * i + 12]
        data = traces(local, panel, stock, R)
        s = np.linspace(0, length, 77)
        correction = lift(data, R, length, W, s, 0, side=side)
        trace = CubicHermiteSpline([0, length], data[0, ::2], data[0, 1::2])
        edge = trace(s, 1)[:, :3] + [1, 0, 0]
        _, w, v, raw, g0, h0, g1, h1 = trace(s).T
        normals = []
        for g, h, delta in ((g0, h0, 0), (g1, h1, correction[0, :, 3] / R)):
            hoop = np.column_stack((g, raw - v / R + delta, 1 + h + w / R))
            area = np.cross(hoop, edge)
            assert np.min(area[:, 1]) > 0
            normals.append(area / np.linalg.norm(area, axis=1)[:, None])
        assert np.max(abs(correction[0, :, 3])) > 1e-5
        np.testing.assert_allclose(*normals, atol=2e-13)
        y = np.linspace(0, W, 27)
        first = lift(data, R, length, W, 0, y, side=side)
        if last is not None:
            np.testing.assert_allclose(first[:, :, [0, 1, 3]], last[:, :, [0, 1, 3]], atol=1e-14)
            near = lift(data, R, length, W, 1e-8, y, side=side)
            np.testing.assert_allclose(near[:, :, [0, 1, 3]], last[:, :, [0, 1, 3]], atol=1e-7)
        last = lift(data, R, length, W, length, y, side=side)
    q[:, 2, -1] = 0.2
    with pytest.raises(ValueError, match="normal slope"):
        traces(q[:, :12], panel, stock, R)


@pytest.mark.parametrize("side", [-1, 1])
def test_spatial_derivatives_and_both_variations(side):
    data = random_data()
    s = np.array([0.143, 0.27, 0.75, 0.96])
    y = np.array([0.07, 0.23, 0.09, 0.21])

    def sample(ds=0, dt=0):
        return lift(data, R, L, W, s + ds, y + side * R * dt, side=side)

    result = sample()
    h = 2e-6
    dx = (sample(ds=h) - sample(ds=-h)) / (2 * h)
    dt = (sample(dt=h) - sample(dt=-h)) / (2 * h)
    np.testing.assert_allclose(dx[:, :, [0, 1, 3]], result[:, :, [1, 2, 4]], rtol=1e-7, atol=1e-9)
    np.testing.assert_allclose(dt[:, :, [0, 1, 3]], result[:, :, [3, 4, 5]], rtol=1e-7, atol=1e-9)
    for j in (1, 2):

        def change(a, j=j):
            points = data.copy()
            points[0] += a * data[j]
            return lift(points, R, L, W, s, y, side=side)

        d = (change(h) - change(-h)) / (2 * h)
        np.testing.assert_allclose(d[[0, 3 - j]], result[[j, 3]], rtol=1e-7, atol=1e-9)
    np.testing.assert_array_equal(lift(data, R, L, W, s, W), 0)


def test_smooth_motion_and_loss_of_area():
    data = random_data()
    data[..., 6:] = data[..., 4:6]
    np.testing.assert_array_equal(lift(data, R, L, W, 0.51, 0.07), 0)
    data = random_data()
    data[0] = 0
    correction = lift(data, R, L, W, 0.51, 0.07)
    np.testing.assert_array_equal(correction[:3], 0)
    assert np.linalg.norm(correction[3]) > 1e-4
    # The two nodes are admissible but the axial tangent reverses at midspan.
    data[0, 2, 0] = -L
    with pytest.raises(ArithmeticError, match="positive projection"):
        lift(data, R, L, W, L / 2, 0.0)


def test_integrated_virtual_work_with_thermal_mismatch_and_offset():
    nodes, w = roots_legendre(8)
    t = (nodes + 1) / 2
    x = np.repeat(t, 2 * len(t))
    # Integrate each side of the moving polynomial break separately.
    r = 4 * t * (1 - t)
    y = np.column_stack((np.outer(r, t), r[:, None] + np.outer(1 - r, t))).ravel()
    weights = L * W / 4 * np.column_stack((np.outer(w * r, w), np.outer(w * (1 - r), w))).ravel()
    ref = np.array([R, 1, 0, 0, 0, 0])
    thermal = np.array([0.1, 0.2, 0, 0.08, -0.09, 0])
    transform = np.eye(6)
    transform[:3, 3:] = 0.22 * np.eye(3)
    C = transform.T @ np.diag([6.0, 6.0, 2.0, 0.3, 0.3, 0.1]) @ transform
    data = random_data()

    def response(step):
        values = data.copy()
        values[0] += step * data[2]
        correction = lift(values, R, L, W, x * L, y * W)
        # A linear transverse continuation of the same raw Hermite traces.
        fields = np.zeros((4, len(x), 6, 3))
        for i, row in enumerate(values):
            curve = CubicHermiteSpline([0, L], row[::2], row[1::2])
            for j in range(3):
                traces = curve(x * L, j)
                slopes = traces[:, [6, 3, 7]]
                fields[i, :, j] = traces[:, :3] + (y * W)[:, None] * slopes
                if j < 2:
                    fields[i, :, 3 + j] = slopes * R
        fields[:, :, :, 1] += correction
        work = np.zeros(4)
        for weight, point in zip(weights, fields.transpose(1, 0, 2, 3), strict=True):
            strain = measures(point[0], ref)[0]
            q, a, b, ab = point.reshape(4, 18)
            g, H = np.empty(18), np.empty((18, 18))
            hessian(q, ref, C, thermal, np.zeros(2), g, H)
            work += weight * np.array(
                [strain @ (0.5 * C @ strain - thermal), b @ g, a @ g, a @ H @ b + g @ ab]
            )
        return work

    h = 2e-6
    work = response(0)
    diff = (response(h) - response(-h)) / (2 * h)
    np.testing.assert_allclose(diff[[0, 2]], work[[1, 3]], rtol=1e-7, atol=1e-10)


def test_equilibrium_and_assembled_tangent(monkeypatch):
    from dataclasses import replace

    from tensyl.shells.system.band import multiply

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    study = import_module("benchmarks.wavelet.integration")
    finite = import_module("benchmarks.wavelet.finite")
    base = study.drawing(study.Case("inward", elements=2), angle=0.217)
    model = base.fourier((0, 6), enrichment=study.Fit(stock=3, panel=3))
    case = study.INCREMENT
    system = finite.Cylinder(model, case, order=5)
    band = system.layout.band
    zero = np.zeros(band.size)
    _, linear = model._assemble(zero, case, 1.0, "linear", system.layout, system.load)
    _, initial = system.assemble(zero, 1.0)
    assert np.linalg.norm(linear - initial) < 1e-11 * np.linalg.norm(linear)
    equilibrium = system.solve()
    assert equilibrium.residual < 1e-8 and equilibrium.q[-6 * model.width] < 0
    support = 2 * np.pi * equilibrium.constrained[0]
    assert support - case.axial_force == pytest.approx(1.0e6, rel=1e-10)
    q = equilibrium.q
    direction = np.random.default_rng(605).normal(size=len(q))
    direction[band.fixed] = 0
    h = 1e-6 / np.max(abs(direction))
    forward = system.assemble(q + h * direction, 1.0)[0]
    back = system.assemble(q - h * direction, 1.0)[0]
    expected = (forward - back) / (2 * h)
    expected[band.fixed] = 0
    product = multiply(equilibrium.tangent, direction)
    assert np.linalg.norm(product - expected) < 1e-7 * np.linalg.norm(product)
    with pytest.raises(ValueError, match="plain sharp"):
        finite.Cylinder(model, replace(case, pressure_gradient=1.0))
    with pytest.raises(ValueError, match="linear geometry"):
        model.solve(case)


@pytest.mark.parametrize("kind", ["tension", "thermal", "bend", "twist"])
def test_reference_strip_balance(kind, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    compare = import_module("benchmarks.wavelet.finite_check").compare
    result = compare(kind)
    assert result["pressure"] == 0 and result["residual"] <= 1e-9
    assert abs(result["axial_start"] + result["axial"]) < 1e-3
    if kind in ("tension", "thermal"):
        assert result["axial"] == 2e5
        assert result["axial_motion"] == pytest.approx(result["exact_motion"], abs=1e-11)
        assert result["recovered_force"] == pytest.approx(2e5, abs=1e-3)
    else:
        assert result["reaction"] == pytest.approx(-result["end"], rel=1e-7)
        assert result["reaction"] < 0


def test_virtual_work_across_each_edge_under_uniform_radial_expansion(monkeypatch):
    """Hoop force includes moment work as the physical lever changes."""
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    seam = import_module("benchmarks.wavelet.seam")
    system = seam.problem("twist", 4, 6, 5, 4, 6)
    radius = system.ref[0]
    q = np.zeros((system.mesh.size, system.model.width))
    expansion = 0.002
    q[2::6, 0] = expansion
    centers = np.array([0.213, 1.0, 1.787])
    result = seam.compare(system, q.ravel(), centers)
    stretch = 1 + expansion / radius
    strain = np.array([0, (stretch**2 - 1) / 2, 0, 0, expansion / radius**2, 0])
    for edge in result:
        assert edge["normal_gap"] < 1e-12
        for name, C in (("panel", system.mesh.abd[0]), ("stock", system.section)):
            N, M = (C @ strain)[[1, 4]]
            expected = np.array([0, 0, stretch * N + M / radius, stretch * M])
            np.testing.assert_allclose(
                edge[name], np.tile(expected, (len(centers), 1)), rtol=1e-10, atol=1e-6
            )
    with pytest.raises(ValueError, match="inside elements"):
        seam.compare(system, q.ravel(), np.array([0.6]), width=0.2)


def test_recorded_seam_windows_include_both_edges_and_all_trials(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    seam = import_module("benchmarks.wavelet.seam")
    review = import_module("benchmarks.wavelet.review")
    entries = review.rows("finite/seam") + review.rows("finite/wider")
    result = seam.audit(entries)
    assert len(result) == 59
    for row in result:
        if row["kind"] in {"tension", "thermal"}:
            assert row["force"]["difference"] < 1e-9
            assert row["couple"]["difference"] < 1e-10
    for kind, limit in (("twist", 0.31), ("bend", 0.28), ("heated", 1.30)):
        rows = [r for r in result if r["kind"] == kind]
        assert rows[0]["force"]["difference"] > 100
        assert rows[-1]["force"]["difference"] < limit
        assert rows[-1]["couple"]["difference"] < 0.003
    with pytest.raises(ValueError, match="Missing"):
        seam.audit(entries[:-1])
    with pytest.raises(ValueError, match="200 mm"):
        seam.summary(dict(entries[0], width=0.1))


def test_jump_balances_the_signed_force_on_a_loaded_edge(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    loads = import_module("benchmarks.wavelet.seam_load")
    row = loads.run(4, 6, 4, traction=-5000)
    assert row["pressure"] == 0 and row["applied"] == -60000
    assert row["support"] == pytest.approx(60000, rel=1e-10)
    loaded, free = row["readings"]
    assert loaded["applied"] == -5000 and free["applied"] == 0
    jump = np.array(loaded["panel"]) - np.array(loaded["stock"])
    assert np.max(abs(jump[:, 0] + 5000)) < 550
    assert loaded["imbalance"] > 100
    reference = import_module("benchmarks.wavelet.review").rows("finite/line")
    assert len(reference) == 7
    for trial in reference[-2:]:
        assert trial["support"] == pytest.approx(-60000, rel=1e-10)
        for edge in trial["readings"]:
            assert edge["imbalance"] < 0.17
            assert edge["couple"] < 0.00014


@pytest.mark.parametrize("pressure", [-2e4, 1e5])
def test_deformed_cap_thrust_and_skin_work(monkeypatch, pressure):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    study = import_module("benchmarks.wavelet.pressure")
    row = study.compare(pressure, 4, 6, 4)
    assert row["area"][0] == pytest.approx(np.pi, abs=1e-12)
    assert (row["area"][1] - np.pi) * pressure > 0
    assert row["extension"] * pressure > 0
    assert abs(row["start"]) < 1e-4
    assert row["relative"] < 1e-8
    assert row["work"] == pytest.approx(row["cap_thrust"] + row["skin_work"], rel=1e-8)


def test_pressure_tangent_includes_the_moving_normal_and_land_lift(monkeypatch):
    from dataclasses import replace

    import tensyl as ts

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    study = import_module("benchmarks.wavelet.pressure")
    model = study.specimen("twist", 2, 6, 12, 4)
    p = ts.Case("pressure", pressure=1e5, caps=True)
    system = study.Cylinder(model, p)
    other = study.Cylinder(model, replace(p, pressure=0.0))
    band = system.layout.band
    rng = np.random.default_rng(84893)
    q, v, d = rng.normal(size=(3, band.size))
    for x in (q, v, d):
        x[band.fixed] = 0
    q *= 1e-3
    delta = other.assemble(q, 1.0)[1] - system.assemble(q, 1.0)[1]
    tangent = 2 * np.pi * np.einsum("ei,eij,ej", v[band.indices], delta, d[band.indices])

    def variation(h):
        skin, caps, _ = study.surface(system, q + h * d, v)
        return p.pressure * (skin + caps)

    for h in (1e-6, 1e-7):
        assert tangent == pytest.approx((variation(h) - variation(-h)) / (2 * h), rel=1e-7)


def test_twist_degree_changes_can_reverse_the_small_radial_jump(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]))
    seam = import_module("benchmarks.wavelet.seam")
    records = import_module("benchmarks.wavelet.review").rows("finite/radial")
    for r, space in zip(records, seam.TWIST, strict=True):
        assert r["kind"] == "twist"
        assert (r["elements"], r["cutoff"], r["degree"], r["lift_order"]) == space
        assert seam.summary(r)["force"]["difference"] < 0.05
    edge = [r["readings"][1] for r in records[:3]]
    assert all(e["theta"] == pytest.approx(0.317) for e in edge)
    jump = [e["panel"][-1][1] - e["stock"][-1][1] for e in edge]
    assert jump[0] > 0 > jump[1] and jump[2] > 0
    a, b = (seam.summary(r)["force"]["difference"] for r in records[5:7])
    assert abs(a - b) < 2e-10
