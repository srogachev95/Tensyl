"""Angular integration, force pickup and consistency with the wider Fourier operator."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
METAL = ts.IsotropicMaterial(70e9, 0.3, density=2700, alpha=23e-6)
PANEL = ts.prepare(ts.Skin(thickness=0.002, material=METAL))
WELD = ts.prepare(ts.Skin(thickness=0.004, material=METAL, offset=-0.001))
BANDS = ts.Land(count=10, section=WELD, width=0.075)
FILL = ts.Case(name="fill", pressure=50000, caps=True)


CYLINDER = ts.Cylinder(1.5, 4)


def tube(*, section=PANEL, surface=CYLINDER, n=16):
    shell = ts.Shell(surface=surface, section=section, elements=n)
    return ts.Assembly({"wall": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())


def test_two_thicknesses_under_equal_strain():
    metal = ts.IsotropicMaterial(70e9, 0, density=2700, alpha=23e-6)
    sheet = ts.prepare(ts.Skin(thickness=0.002, material=metal))
    weld = ts.prepare(ts.Skin(thickness=0.004, material=metal))
    base = tube(section=sheet)
    model = base.with_regions({"wall": (replace(BANDS, section=weld),)}).fourier(orders=[0, 10, 20])
    eps = 0.002
    temp = 18.0
    solution = model.solve(ts.Case(name="pull", extension=eps * 4))
    a = solution.at("wall", u=0.5, theta=0)
    b = solution.at("wall", u=0.5, theta=0.31)
    strain = eps + eps**2 / 2
    assert a.strain[0] == pytest.approx(strain, rel=1e-12)
    assert b.strain[0] == pytest.approx(strain, rel=1e-12)
    assert a.membrane_force[0] / b.membrane_force[0] == pytest.approx(2)
    # First Piola end force from differentiated Green strain and integrated gauge.
    area = 0.002 * (2 * np.pi * 1.5 + 10 * 0.075)
    expected = area * metal.E * strain * (1 + eps)
    assert solution.reactions[1, 0, 0] == pytest.approx(expected, rel=2e-13)
    assert model.mass == pytest.approx(area * 4 * 2700)
    table = solution.pickup("wall", u=[0.25, 0.5, 1])
    np.testing.assert_allclose(table["pickup"], 2, rtol=1e-12)
    np.testing.assert_allclose(table["land_share"], 0.004 * 10 * 0.075 / area, rtol=1e-12)
    # At equal strain the energy ratio also follows from area alone.
    panel, seam = solution.resolution()
    assert seam.participation == pytest.approx(0.004 * 10 * 0.075 / area, rel=1e-12)
    assert panel.participation + seam.participation == pytest.approx(1.0)
    total = table["land_force"] + table["acreage_force"]
    np.testing.assert_allclose(total, expected / (1 + eps), rtol=1e-12)
    assert solution.pickup("wall", u=0.5, by_land=True)["copies"].to_list() == [10]
    # Uniform temperature and a common coefficient of expansion must be
    # stress free under compatible unconstrained expansion. On the clamped
    # cuts use the exact axial reaction for nu=0 and linear kinematics.
    heat = model.solve(ts.Case(name="heat", delta_temperature=temp), geometry="linear")
    # Restrained hoop expansion near the clamps redistributes axial
    # force through shear. Only the total at a cut follows from balance.
    cut = heat.pickup("wall", u=[0, 0.2, 0.5, 1])
    np.testing.assert_allclose(
        cut["land_force"] + cut["acreage_force"], -area * metal.E * 23e-6 * temp, rtol=1e-12
    )
    assert heat.reactions[1, 0, 0] == pytest.approx(-area * metal.E * 23e-6 * temp, rel=1e-12)


def test_clocking_edge_limits_and_uniform_section_limit():
    base = tube()

    def prep(land):
        return base.with_regions({"wall": (land,)}).fourier(orders=range(0, 41, 10))

    a = prep(BANDS).solve(FILL)
    rotated = prep(replace(BANDS, angle=0.125, quadrature=23)).solve(FILL)
    assert a.residual < 1e-8
    # Angular covariance tests both quadrature and sine-phase signs.
    for n in (0, 10, 20, 30, 40):
        np.testing.assert_allclose(
            rotated.amplitude(n) * np.exp(1j * n * 0.125), a.amplitude(n), rtol=1e-9, atol=1e-13
        )
    assert np.max(abs(a.amplitude(10))) > 1e-5
    same = prep(replace(BANDS, section=PANEL)).solve(FILL)
    np.testing.assert_allclose(same.amplitude(0), base.solve(FILL).displacements, atol=1e-12)
    np.testing.assert_allclose(same.amplitude(10), 0, atol=1e-13)
    seam = a.at("wall", u=0.5, theta=0.025)
    other = a.at("wall", u=0.5, theta=0.025, region="acreage")
    assert seam.section is WELD and other.section is PANEL
    np.testing.assert_array_equal(seam.strain, other.strain)
    assert abs(seam.membrane_force[0] - other.membrane_force[0]) > 100
    with pytest.raises(ValueError, match="outside"):
        a.at("wall", u=0.5, theta=0, region="acreage")
    with pytest.raises(ValueError, match="crosses"):
        a.at("wall", u=0.5, theta=[0, 0.2])
    with pytest.raises(ValueError, match="sector"):
        base.with_regions({"wall": (BANDS,)}).fourier(orders=[0, 3])


@pytest.mark.parametrize("surface", [ts.Cylinder(1.5, 4), ts.ConicalFrustum(1.0, 1.5, 4)])
def test_analytic_band_moments_and_directional_derivative(surface):
    base = tube(surface=surface, n=8)
    model = base.with_regions({"wall": (BANDS,)}).fourier(orders=[0, 2, 8, 10, 20])
    proj = model._projection
    strip = proj.strips[0]
    radius = strip.reference[..., 0]
    angle = 0.075 / radius
    # Each sector has five lands. Order eight cancels and order ten
    # integrates analytically across the physical arc at each radius.
    phi = strip.phi
    weights = strip.weights / base._mesh.weights[..., None]
    for n, k in [(0, 0), (8, 3), (10, 5), (20, 7)]:
        exact = angle / BANDS.period * np.sinc(n * angle / (2 * np.pi)) if n % 10 == 0 else 0.0
        np.testing.assert_allclose(np.sum(weights * phi[..., 0, k], axis=-1), exact, atol=2e-15)
    rng = np.random.default_rng(322)
    q = rng.normal(size=(8, 12 * model.width)) * 1e-5
    v = rng.normal(size=q.shape)
    args = base._args(FILL, 1.0)
    f, k = proj.derivatives(q, args, 0.0)
    np.testing.assert_allclose(f, proj.residual(q, args, 0.0), rtol=1e-11, atol=1e-6)
    dv = proj.product(q, v, args, 0.0)
    np.testing.assert_allclose(np.einsum("eij,ej->ei", k, v), dv, rtol=1e-9, atol=1e-5)
    h = 1e-8
    diff = (proj.residual(q + h * v, args, 0.0) - proj.residual(q - h * v, args, 0.0)) / (2 * h)
    assert np.linalg.norm(diff - dv) < 1.0e-8 * np.linalg.norm(dv)


def test_full_sector_preserves_symmetry_breaking_work_and_imbalance():
    from tensyl.shells.analysis.matrix_free import CoupledTangent
    from tensyl.shells.system.band import multiply

    base = tube(n=8)
    land = replace(BANDS, count=3, width=0.19, angle=0.4)
    base = base.with_regions({"wall": (land,)})
    sector = base.fourier(orders=[0, 3, 6])
    full = base.fourier(orders=range(7), angles=27)
    a = sector.solve(FILL)
    b = full.solve(FILL)
    assert a.model.base is b.model.base
    for n in (0, 3, 6):
        np.testing.assert_allclose(a.amplitude(n), b.amplitude(n), atol=1e-12)
    for n in (1, 2, 4, 5):
        np.testing.assert_allclose(b.amplitude(n), 0, atol=1e-13)
    op = CoupledTangent(a, range(7), angles=27)
    assert op.equilibrium_residual < 1e-8
    # Trigger all harmonics including those excluded by the smaller
    # equilibrium sector. Compare with a full direct Hessian on that space.
    rng = np.random.default_rng(594)
    v = rng.normal(size=op.shape[0])
    w = rng.normal(size=op.shape[0])
    reference = op.metric.expand(v).ravel() @ multiply(b._tangent, op.metric.expand(w).ravel())
    assert v @ (op @ w) == pytest.approx(reference, rel=1e-9)
    assert w @ (op @ v) == pytest.approx(reference, rel=1e-9)
    op.prepare()
    assert op._action is not None and op._copies == 3
    assert w @ (op @ v) == pytest.approx(reference, rel=1e-9)
    wide = CoupledTangent(a, range(10))
    assert wide.equilibrium_residual > 1e-4
    assert a.equilibrium_error(orders=range(10)) == pytest.approx(wide.equilibrium_residual)
    spectrum = a.equilibrium_spectrum(orders=range(10))
    assert spectrum.filter(retained=True)["order"].to_list() == [0, 3, 6]
    assert max(spectrum["residual"][:9]) < 1e-8
    assert spectrum["residual"][9] == pytest.approx(wide.equilibrium_residual)
    # Independent real-space work against the direct uniform-wall band.
    from tensyl.shells.system.band import solve

    uniform = tube(n=8).fourier(orders=range(10)).solve(FILL, geometry="linear")
    rhs = wide._imbalance.ravel()
    energy = np.pi * rhs @ solve(uniform._tangent, rhs)[0]
    assert spectrum["correction_energy"].sum() == pytest.approx(energy, rel=1e-8)
    assert spectrum["correction_energy"][9] == pytest.approx(energy, rel=1e-8)
    x = a.pickup("wall", u=[0.0, 0.5, 0.72], quadrature=64)
    y = b.pickup("wall", u=[0.0, 0.5, 0.72])
    for key in ("pickup", "acreage_force", "land_mean", "land_share"):
        np.testing.assert_allclose(x[key], y[key], rtol=1e-8)


def test_bending_preserves_signed_patch_forces_and_flags_cancellation():
    # Identical wall everywhere gives a pure cosine in linear bending.
    # Integrate it over four offset bands by hand.
    part = ts.Shell(surface=CYLINDER, section=PANEL, elements=12)
    base = ts.Assembly({"wall": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    land = ts.Land(section=PANEL, count=4, angle=0.33, span=0.19)
    model = base.with_regions({"wall": (land,)}).fourier(orders=[0, 1])
    state = model.solve(
        ts.Case(name="bend"), loads=[ts.BendingMoment(moment=1e5)], geometry="linear"
    )
    ring = state.pickup("wall", u=0.5).row(0, named=True)
    assert ring["pickup"] is None and ring["land_share"] is None
    assert ring["diagnostic"] == ["acreage_mean_near_zero", "ring_mean_near_zero"]
    patches = state.pickup("wall", u=0.5, by_land=True)
    assert patches["land"].to_list() == list(range(4))
    theta = land.angle + np.arange(4) * land.period
    amplitude = state.at("wall", u=0.5, theta=0).membrane_force[0]

    def integral(span):
        return amplitude * 1.5 * 2 * np.sin(span / 2) * np.cos(theta)

    np.testing.assert_allclose(patches["land_force"], integral(0.19), rtol=1e-10)
    np.testing.assert_allclose(
        patches["land_force"] + patches["acreage_force"], integral(land.period), rtol=1e-10
    )
    with pytest.raises(ValueError, match="station"):
        state.pickup("wall", u=[[0.2, 0.5]])
    with pytest.raises(ValueError, match="quadrature"):
        state.pickup("wall", u=[0.2], quadrature=-1)


def test_strength_replays_both_sections_and_restricts_members_to_acreage():
    drawing = ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.02,
        stringers=ts.Ribs(width=0.002, pitch=0.09),
        rings=ts.Ribs(width=0.002, pitch=0.12),
        side="inward",
        material=METAL,
    )
    base = tube(surface=ts.ConicalFrustum(1.0, 1.5, 4.0), section=ts.prepare(drawing), n=8)
    land = replace(BANDS, angle=0.119)
    model = base.with_regions({"wall": (land,)}).fourier(orders=[0, 5, 10])
    r = model.solve(FILL)
    with pytest.raises(ValueError, match="region"):
        r.sample("wall")
    a = r.sample("wall", region="land")
    b = r.sample("wall", region="acreage")
    assert a.region == "land" and b[0].region == "acreage"
    # Two copies per retained sector. The last point of each land is
    # the first point of the following acreage on every cone station.
    np.testing.assert_allclose(a.theta[:, :, a.shape[2] // 2 - 1], b.theta[:, :, 0], atol=2e-15)
    np.testing.assert_allclose(
        a.theta[:, :, 0], land.angle - 0.0375 / a.radius[:, :, 0], atol=1e-15
    )
    np.testing.assert_allclose(a.strain[:, :, a.shape[2] // 2 - 1], b.strain[:, :, 0], atol=1e-14)
    reports = r.resolution()
    assert [s.region for s in reports] == ["acreage", "land"]
    assert reports[0].pitch == (0.12, 0.09) and reports[1].pitch is None
    assert sum(s.participation for s in reports) == pytest.approx(1.0)
    table = r.strength()
    assert set(table["region"]) == {"land", "acreage"}
    for row in table.iter_rows(named=True):
        assert "review_land_boundary" in row["diagnostic"]
        if row["feature"] == "member":
            assert row["region"] == "acreage"
        if row["quantity"] not in ("N11", "M22", "sigma11", "axial_stress"):
            continue
        fiber = row["fiber"]
        probe = ts.Probe(
            "wall",
            row["quantity"],
            u=row["u"],
            theta=row["theta"],
            side=row["side"],
            region=row["region"],
            fiber=fiber,
            member=row["label"] if row["feature"] == "member" else None,
        )
        assert probe(r) == pytest.approx(row["value"], rel=1e-9, abs=1e-7)
    with pytest.raises(ValueError, match="same longitudinal"):
        ts.strength([r, base.solve(replace(FILL, name="uniform"))])


def test_strip_spatial_rates_exclude_taper_motion_and_other_strips():
    from tensyl.shells.results.resolution import _strip_rates

    radius = np.linspace(1.0, 1.5, 8)[None, :]
    theta = BANDS._grid(radius, 2, "land", 60)
    # Gradient in a linear field with a different constant in each
    # disconnected strip. Fixed-theta derivative should vanish exactly.
    values = (
        2 * theta[..., None] + np.repeat(np.arange(5), theta.shape[2] // 5)[None, None, :, None]
    )
    ds, hoop = _strip_rates(values, theta, radius, np.diff(radius, axis=1), 5)
    assert ds == pytest.approx(0.0, abs=1e-12)
    assert hoop == pytest.approx(2.0, abs=1e-12)


def test_repeated_tangent_on_tapered_strips_includes_joint_work(monkeypatch):
    from tensyl.shells.analysis.matrix_free import CoupledTangent
    from tensyl.shells.system import action as tangent_action

    parts = {
        "a": ts.Shell(surface=ts.ConicalFrustum(1.0, 1.25, 2.0), section=PANEL, elements=4),
        "b": ts.Shell(surface=ts.ConicalFrustum(1.25, 1.5, 2.0), section=WELD, elements=4),
    }
    base = ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge.clamped())
    strip = replace(BANDS, count=6, angle=0.35)
    shell = base.with_regions({"a": (strip,)}).fourier(orders=[0, 3, 6])
    state = shell.solve(replace(FILL, delta_temperature=4.0))
    # With 27 points the equilibrium repeats exactly on the evaluated
    # grid. With 28, evaluate all points to avoid any interpolation.
    for angles, copies in ((27, 3), (28, 1)):
        op = CoupledTangent(state, range(7), angles=angles)
        v = np.random.default_rng(72).normal(size=op.shape[0])
        direct = op @ v
        op.prepare()
        assert op._copies == copies and op._action is not None
        assert np.linalg.norm(op @ v - direct) < 1e-11 * np.linalg.norm(direct)
    monkeypatch.setattr(tangent_action, "_MAX_BYTES", 1)
    op = CoupledTangent(state, range(7), angles=28)
    op.prepare()
    assert op._action is None
    np.testing.assert_allclose(op @ v, direct, atol=1e-12)


@pytest.mark.parametrize("band", [BANDS, replace(BANDS, width=None, span=0.05)])
def test_size_angular_coverage_and_stock_together(band):
    base = tube(surface=ts.ConicalFrustum(1.0, 1.5, 4))
    model = base.with_regions({"wall": (band,)}).fourier(orders=[0, 10, 20], angles=17)
    dims = model.dimensions
    gradient = model.mass_gradient()
    assert list(gradient) == list(dims)
    assert gradient["wall.land.angle"] == gradient["wall.land.offset"] == 0
    area = np.pi * 2.5 * np.hypot(4, 0.5)
    coverage = 10 * (0.075 * np.hypot(4, 0.5) if band.width else 0.05 * area / (2 * np.pi))
    assert gradient["wall.thickness"] == pytest.approx(2700 * (area - coverage))
    assert gradient["wall.land.thickness"] == pytest.approx(2700 * coverage)
    for name, x in dims.items():
        change = 1.0e-4
        resized = model.resize({name: x + change})
        assert resized.mass - model.mass == pytest.approx(change * gradient[name], abs=1e-12)
        assert resized.orders == model.orders and resized.angles == 17
        assert resized.base._mesh.shape is base._mesh.shape
    resized = model.resize(
        {
            "wall.thickness": 0.0022,
            "wall.land.thickness": 0.0044,
            "wall.land.offset": -0.0011,
            "wall.land.angle": -0.1,
        }
    )
    assert resized.regions["wall", "land"].angle == pytest.approx(band.period - 0.1)
    assert resized.mass == pytest.approx(1.1 * model.mass)
    assert model.dimensions == dims
    with pytest.raises(ValueError, match="Unknown dimension"):
        model.resize({"wall.land.count": 12})
    with pytest.raises(ValueError, match="overlap|positive acreage"):
        model.resize({"wall.land." + ("width" if band.width else "span"): 2})
