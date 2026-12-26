"""Cross-check both boundary terms and both material contributions by re-solving."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")

METAL = ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23e-6)
PANEL = ts.prepare(
    ts.Orthogrid(
        material=METAL,
        skin_thickness=0.002,
        total_height=0.016,
        stringers=ts.Ribs(width=0.002, pitch=0.08),
        rings=ts.Ribs(width=0.003, pitch=0.1),
        side="inward",
    )
)
WELD = ts.prepare(ts.Skin(thickness=0.004, material=replace(METAL, alpha=16e-6), offset=-0.001))
CASE = ts.Case(name="heat", pressure=25000, caps=True, extension=-0.0002, delta_temperature=8.0)
MOMENT = ts.RingLoad(order=2, cosine=(0, 1350, 50), sine=(0, 260, 0))
PROBES = {
    "plate": ts.Probe("wall", "sigma11", u=0.96, theta=0.26, region="land", fiber="outward"),
    "plate resultant": ts.Probe("wall", "M11", u=0.08, theta=0.26),
    "rib": ts.Probe("wall", "axial_stress", u=0.96, theta=1.0, member="stringer", fiber="inward"),
    "panel resultant": ts.Probe("wall", "N22", u=0.32, theta=0.82, region="acreage"),
    "rim": ts.Probe("wall", "radial", u=1.0, theta=0.11),
}


def shell(*, cone=False, arc=False, section=WELD):
    surface = ts.ConicalFrustum(1.0, 1.5, 2.0) if cone else ts.Cylinder(1.5, 2.0)
    parts = {"wall": ts.Shell(surface=surface, section=PANEL, elements=8)}
    if not cone:
        parts = {"foot": ts.Shell(surface=ts.Cylinder(1.5, 0.8), section=WELD, elements=4), **parts}
    base = ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge(axial=True))
    band = ts.Land(
        section=section,
        count=4,
        angle=0.25,
        span=0.12 if arc else None,
        width=None if arc else 0.17,
    )
    return base.with_regions({"wall": (band,)}).fourier(orders=[0, 2, 4, 6])


@pytest.mark.parametrize(
    "geometry,cone,arc",
    [("linear", False, False), ("nonlinear", False, True), ("nonlinear", True, False)],
)
def test_complete_rebuilds_with_heat_and_an_unsymmetric_load(geometry, cone, arc):
    model = shell(cone=cone, arc=arc)

    def solve(m, case=CASE, f=1.0):
        load = replace(
            MOMENT,
            cosine=tuple(x * f for x in MOMENT.cosine),
            sine=tuple(x * f for x in MOMENT.sine),
        )
        return m.solve(case, loads=[load], geometry=geometry, tolerance=1e-10)

    def response(key, x):
        if key in model.dimensions:
            s = solve(model.resize({key: x}))
        elif key == "load.0.scale":
            s = solve(model, f=x)
        else:
            s = solve(model, replace(CASE, **{key: x}))
        return np.array([p(s) for p in PROBES.values()])

    r = solve(model)
    width = "wall.land.span" if arc else "wall.land.width"
    keys = (
        width,
        "wall.land.angle",
        "wall.land.offset",
        "wall.land.thickness",
        "wall.skin_thickness",
        "wall.stringer_width",
        "pressure",
        "delta_temperature",
        "extension",
        "load.0.scale",
    )
    g = r.linearize(PROBES, wrt=keys)
    assert g.method == "adjoint"
    np.testing.assert_allclose(g.values, [p(r) for p in PROBES.values()], rtol=1e-14)
    assert g.direct[0, 2] == pytest.approx(2 * g.direct[0, 3], rel=1e-14)
    assert not g.direct[:2, 4:6].any() and not g.direct[2:4, 2:4].any()
    assert not g.direct[:, :2].any()
    assert np.all(abs(g.jacobian[:, 1]) > 0)
    scale = g.inputs[None, :] / g.values[:, None]
    direct = r.linearize(PROBES, wrt=keys, method="direct")
    np.testing.assert_allclose((direct.jacobian - g.jacobian) * scale, 0, atol=1e-7)
    for i, key in enumerate(keys):
        x = g.inputs[i]
        h = abs(x) * 1e-4
        fd = (response(key, x + h) - response(key, x - h)) / (2 * h)
        # Compare dimensionless changes over a full nominal input. Allow
        # central-difference error and roundoff in the two Newton solves.
        np.testing.assert_allclose((g.jacobian[:, i] - fd) * scale[:, i], 0, atol=3e-6, err_msg=key)


def test_edge_material_can_jump_but_the_fourier_displacement_is_continuous():
    model = shell()
    theta = 0.25 + 0.5 * 0.17 / 1.5
    r = model.solve(CASE)
    edge = ts.Probe("wall", "N11", u=0.4, theta=theta, region="acreage")
    both = {"panel": edge, "weld": replace(edge, region="land")}
    with pytest.raises(ValueError, match="moving land edge"):
        r.linearize(both)
    g = r.linearize(both, wrt=("wall.skin_thickness", "wall.land.thickness"))
    assert g.direct[0, 1] == g.direct[1, 0] == 0
    assert g.values[0] != g.values[1]
    q = ts.Probe("wall", "radial", u=0.4, theta=theta)
    v = r.linearize({"r": q})
    assert v.variables == tuple(model.dimensions)


def test_same_section_has_no_width_or_rotation_effect():
    model = shell(section=PANEL)
    r = model.solve(CASE)
    g = r.linearize({"v": PROBES["rim"]}, wrt=("wall.land.width", "wall.land.angle"))
    assert np.all(g.jacobian == 0)
    opaque = ts.prepare(ts.isotropic_plate(replace(METAL, alpha=None), 0.004))
    assert opaque.thermal is None
    state = shell(section=opaque).solve(replace(CASE, delta_temperature=0))
    with pytest.raises(ValueError, match="distinct variables"):
        state.linearize({"v": PROBES["rim"]}, wrt="delta_temperature")
    assert state.linearize({"v": PROBES["rim"]}, wrt="wall.land.width").jacobian[0, 0] != 0
