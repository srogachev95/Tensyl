"""Move physical edges through a sector while differentiating at fixed azimuth."""

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")

import tensyl as ts
from tensyl.geometry.meridian import CircularArc, EllipsoidalHead, Meridian, meridian
from tensyl.shells.system import moving

PERIOD = np.pi / 3
SHAPES = (
    ts.Cylinder(1.5, 3),
    ts.ConicalFrustum(1.0, 2.0, 3.0),
    ts.ConicalFrustum(2.0, 1.0, 3.0),
    ts.Sphere(1.5),
    EllipsoidalHead(radius=1.5, depth=0.72, end="start"),
    CircularArc(radius_start=1.0, radius=0.4, angle_start=0.7, angle_end=-0.3),
    None,
)


@pytest.fixture(scope="module", autouse=True)
def benchmark_imports():
    with pytest.MonkeyPatch.context() as paths:
        paths.syspath_prepend(str(Path(__file__).parents[1]))
        yield


def profile(surface, u):
    if surface is not None:
        return meridian(surface, u)
    return Meridian(
        3 * u + 0.25 * u**2,
        1 + u + 0.2 * u**3,
        3 + 0.5 * u,
        1 + 0.6 * u**2,
        np.full_like(u, 0.5),
        1.2 * u,
    )


def basis(surface, u, theta):
    g = profile(surface, u)
    c = moving.arc(g, (-0.05 + 0.12 * u - 0.04 * u**2, 0.12 - 0.08 * u, -0.08))
    w = moving.arc(g, (0.2 + 0.02 * u**2, 0.04 * u, 0.04))
    r = moving.arc(g, (g.radius, g.radius_u, g.radius_uu))
    a = moving.aperture(w, r)
    amp = moving.arc(g, (u + u**3, 1 + 3 * u**2, 6 * u))
    return moving.product(amp, moving.columns(theta, c, a, PERIOD, 4))[..., 0]


@pytest.mark.parametrize("surface", SHAPES)
def test_all_spatial_derivatives_on_the_actual_meridian(surface):
    u = np.linspace(0.21, 0.83, 17)
    theta = -0.05 + 0.12 * u - 0.04 * u**2 + 0.018 * np.sin(13 * u)
    theta[::2] += PERIOD

    # Integrate the normalized quadratic Legendre curvature twice
    # independently. The parent of degree four is a single quartic.
    def field(u, theta):
        c = -0.05 + 0.12 * u - 0.04 * u**2
        dist = (theta - c + PERIOD / 2) % PERIOD - PERIOD / 2
        t = 0.5 + profile(surface, u).radius * dist / (0.2 + 0.02 * u**2)
        return (u + u**3) * np.sqrt(5) / 2 * t**2 * (1 - t) ** 2

    h = 0.00012
    grid = np.arange(-2, 3)
    raw = field(u[:, None, None] + h * grid[:, None], theta[:, None, None] + h * grid)
    d = np.array([1, -8, 0, 8, -1]) / (12 * h)
    dd = np.array([-1, 16, -30, 16, -1]) / (12 * h**2)
    g = profile(surface, u)
    speed = g.speed
    rate = (g.x_u * g.x_uu + g.radius_u * g.radius_uu) / speed**2
    old = raw[:, :, 2] @ d
    expected = np.column_stack(
        (
            raw[:, 2, 2],
            old / speed,
            (raw[:, :, 2] @ dd - rate * old) / speed**2,
            raw[:, 2] @ d,
            (d @ raw @ d) / speed,
            raw[:, 2] @ dd,
        )
    )
    np.testing.assert_allclose(basis(surface, u, theta), expected, rtol=2e-6, atol=1e-7)


def test_moving_one_sided_limit_and_termination():
    center = (0.02, 0.3, 0.04)
    a = (0.14, -0.22, 0.4)
    theta = np.array([0.02 - 0.07, PERIOD + 0.02 + 0.07])
    inner = moving.columns(theta, center, a, PERIOD, 7, interior=True)
    np.testing.assert_array_equal(inner[:, [0, 1, 3]], 0)
    np.testing.assert_array_equal(moving.columns(theta, center, a, PERIOD, 7), 0)
    speed = np.array([center[1] - a[1] / 2, center[1] + a[1] / 2])
    np.testing.assert_allclose(inner[:, 4] + speed[:, None] * inner[:, 5], 0, atol=1e-12)
    np.testing.assert_allclose(inner[:, 2] - speed[:, None] ** 2 * inner[:, 5], 0, atol=1e-12)
    with pytest.raises(ValueError, match="Terminate"):
        moving.aperture((0.2, 0.0, 0.0), (0.0, 1.0, 0.0))
    with pytest.raises(ValueError, match="period"):
        moving.columns(0.0, center, (1.2, 0.0, 0.0), PERIOD, 4)


@pytest.mark.parametrize(
    "name", ("straight", "growing", "shrinking", "sphere", "ellipsoid", "knuckle")
)
def test_fourier_limit_includes_both_moving_material_edges(name):
    from benchmarks.wavelet import moving as trial

    base = trial.prepare(trial.PROFILES[name], 4)
    strip = trial.Strip(sweep=0.0, taper=0.0)
    land = ts.Land(wall=trial.LAND, count=6, width=strip.width, angle=strip.angle)
    model = base.with_regions({"wall": (land,)}).fourier(orders=(0, 6, 12), enrichment="off")
    case = ts.Case(name="compression", axial_force=-1e6, caps=True)
    layout = model._layout(case)
    band = layout.band
    _, blocks = model._assemble(
        np.zeros(band.size), case, 1.0, "linear", layout, model._forces(case, ())
    )
    want = np.zeros((band.size, band.size))
    for ids, block in zip(band.indices, blocks, strict=True):
        want[np.ix_(ids, ids)] += block
    got = trial.stiffness(base, strip, degree=3, bands=2, path="moving", points=28).toarray()
    assert np.linalg.norm(got - want) < 2e-13 * np.linalg.norm(want)


def test_fixed_and_following_supports_coincide_on_a_straight_land():
    from benchmarks.wavelet import moving as trial

    base = trial.prepare(trial.PROFILES["straight"], 4)
    strip = trial.Strip(sweep=0, taper=0)
    stationary = trial.stiffness(base, strip, path="middle").toarray()
    for path in ("moving", "nodal"):
        K = trial.stiffness(base, strip, path=path).toarray()
        np.testing.assert_allclose(K, stationary, rtol=1e-13, atol=1e-7)
        state = trial.solve(base, strip, path=path)
        assert state["axial_start"] == pytest.approx(1e6, abs=1e-5)
        assert state["balance"] < 1e-10


@pytest.mark.parametrize("variable", ("angle", "width", "sweep", "taper"))
def test_moving_load_work_includes_the_change_of_basis_and_limits(variable):
    from benchmarks.wavelet import moving as trial

    row = trial.sensitivity("ellipsoid", variable)
    assert row["central"][1] == pytest.approx(row["derivative"], rel=2e-6, abs=1e-7)


@pytest.mark.parametrize("path", ("middle", "nodal", "moving"))
def test_turn_the_drawing_and_field_through_integration_points(path):
    from benchmarks.wavelet import moving as trial

    base = trial.prepare(trial.PROFILES["shrinking"], 4)
    K = trial.stiffness(base, trial.Strip(), path=path, points=24).toarray()
    rng = np.random.default_rng(34669)
    q = rng.normal(size=(base._mesh.size, 8))
    work = q.ravel() @ K @ q.ravel()
    for turn in (-0.18, -0.013, 0.13):
        R = np.eye(8)
        for j, order in ((1, 6), (3, 12)):
            c, s = np.cos(order * turn), np.sin(order * turn)
            R[j : j + 2, j : j + 2] = ((c, -s), (s, c))
        strip = trial.Strip(angle=trial.Strip().angle + turn)
        rotated = trial.stiffness(base, strip, path=path, points=24)
        v = (q @ R.T).ravel()
        assert v @ rotated @ v == pytest.approx(work, rel=2e-13)


@pytest.mark.parametrize("name", ("pad", "runout", "remote"))
def test_nested_meridian_support_and_internal_work(name):
    from benchmarks.wavelet.runout import study

    trials = list(study(name, 32, bands=2, degree=6))
    assert len(trials) == 5
    assert trials[0]["coordinates"] < trials[-1]["coordinates"]
    assert trials[-1]["omitted"] == 0
    for row in trials:
        assert row["balance"] < 1e-10
        assert row["axial_start"] == pytest.approx(1e6, abs=1e-5)
        assert row["work"] > row["fourier_work"]
        assert row["full_work"] - row["work"] == pytest.approx(row["omitted"], abs=1e-8)
        for cut in row["cuts"]:
            assert cut["sides"][0] == pytest.approx(cut["sides"][1], abs=1e-8)
            assert cut["full"][0] == pytest.approx(cut["full"][1], abs=1e-8)
    assert trials[1]["omitted"] < trials[0]["omitted"]


def test_never_round_a_land_or_a_support_to_the_nearest_node():
    from benchmarks.wavelet import moving as trial
    from benchmarks.wavelet.runout import limits

    base = trial.prepare(trial.PROFILES["growing"], 8)
    with pytest.raises(ValueError, match="meridian node"):
        trial.stiffness(base, trial.Strip(), path="moving", extent=(0.3, 0.5))
    with pytest.raises(ValueError, match="Fit both"):
        limits(base.assembly.parts["wall"].stations, (0.25, 0.51), 8, 5)


@pytest.mark.parametrize("end", ("start", "end"))
def test_cartesian_limits_leave_transverse_motion_and_tilt_at_a_pole(end):
    from benchmarks.wavelet.moving import PANEL

    from tensyl.shells.system.fourier import restriction

    part = ts.Shell(
        surface=ts.EllipsoidalHead(radius=1.5, depth=1.5, end=end), wall=PANEL, elements=4
    )
    base = ts.Assembly({"wall": part}).prepare(
        start=ts.Edge.clamped() if end == "end" else None,
        end=ts.Edge.clamped() if end == "start" else None,
    )
    case = ts.Case(name="unloaded")
    m = base._mesh
    pole = 0 if end == "start" else -1
    x, r, tx, tr = m.nodes[pole]
    assert abs(r) + abs(tx) < 1e-14

    def expand(order, free):
        v = np.zeros((len(m.nodes), 6), complex)
        v[pole] = free
        return restriction(base, case, order).expand(v.ravel()).reshape(-1, 6)[pole]

    # The meridian tangent is radial at the pole. Axisymmetric axial
    # motion and dilation may remain, but the axial slope vanishes.
    np.testing.assert_allclose(expand(0, [2, 1, 9, 9, 9, 0]), [2, 1, 0, 0, 0, 0])
    # Infinitesimal tilt about Z and a translation along Y have
    # axial motion -tilt*r*cos(theta) and Y motion shift + tilt*x.
    tilt = 0.17
    shift = 0.43 + tilt * x
    np.testing.assert_allclose(
        expand(1, [9, 9, shift, tilt, 9, 9]), [0, 0, shift, tilt, 1j * shift, 0]
    )
    # Cartesian extension along Y and shortening along Z give
    # u_r = r cos(2 theta), u_theta = -r sin(2 theta).
    np.testing.assert_allclose(expand(2, [9, 1, 9, 9, 9, 9]), [0, 1, 0, 0, 0, 1j * tr])
    np.testing.assert_array_equal(expand(3, np.ones(6)), 0)


@pytest.mark.parametrize("pressure", (-1e5, 1e5))
def test_fourier_cap_matches_uniform_sphere_with_bending(monkeypatch, pressure):
    from benchmarks.wavelet import moving as trial
    from benchmarks.wavelet.polar import R
    from benchmarks.wavelet.polar import trial as polar

    monkeypatch.setattr(trial, "LAND", trial.PANEL)
    row = polar(16, 1 / 8, pressure=pressure, bands=2)
    # Uniform dilation has strain d/R and change of curvature d/R²
    # in both directions. Include both terms in the area energy.
    d = pressure * R**2 * (1 - 0.27) / (2 * 0.01 * 70e9) / (1 + 0.01**2 / (12 * R**2))
    assert row["diameter"] == pytest.approx(2 * d, rel=1e-10, abs=0)
    assert row["radial"] == pytest.approx(d, rel=1e-10, abs=0)
    assert row["work"] == pytest.approx(4 * np.pi * R**2 * pressure * d, rel=1e-10)
    assert abs(row["axial_reaction"]) < 1e-5


def test_shrink_the_fourier_cap_with_the_same_terminated_land():
    from benchmarks.wavelet.polar import trial

    a, b, c = [trial(32, cap, bands=2) for cap in (1 / 4, 1 / 8, 1 / 16)]
    assert a["coordinates"] < b["coordinates"] < c["coordinates"]
    assert a["work"] < b["work"]
    assert b["work"] == pytest.approx(c["work"], rel=1e-7)
    assert b["diameter"] == pytest.approx(c["diameter"], rel=1e-6)
    assert abs(c["axial_reaction"]) < 1e-6
    with pytest.raises(ValueError, match="Terminate"):
        trial(16, 0.375)
