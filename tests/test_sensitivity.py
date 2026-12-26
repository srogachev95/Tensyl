"""Derivative validation by independent complete analyses and limiting cases."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
pl = pytest.importorskip("polars")

AL = ts.IsotropicMaterial(70e9, 0.33, density=2700.0, alpha=23e-6)
SKIN = ts.Skin(thickness=0.003, material=AL)
GRID = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    material=AL,
    side="inward",
    stringers=ts.Ribs(width=0.002, pitch=0.1),
    rings=ts.Ribs(width=0.002, pitch=0.15),
)
CASE = ts.Case(name="run", pressure=80000.0, caps=True, axial_force=-1.0e5, delta_temperature=-20.0)
P = {
    "tip": ts.Probe("tube", "axial_stress", u=0.0, member="stringer", fiber="inward", theta=0.37),
    "eqv": ts.Probe("tube", "von_mises", u=0.18, fiber="inward", theta=0.22),
    "hoop": ts.Probe("base", "N22", u=1.0, theta=0.1),
    "rad": ts.Probe("base", "radial", u=0.71),
    "cur": ts.Probe("base", "curvature11", u=0.82),
    "ring": ts.Probe("tube", "axial_stress", u=0.16, member=1, fiber="centroid"),
    "skin": ts.Probe("tube", "sigma11", u=0.0, fiber="outward"),
    "m": ts.Probe("tube", "M22", u=0.07, theta=0.2),
}


def fixture():
    return ts.Assembly(
        {
            "base": ts.Shell(surface=ts.Cylinder(1.5, 1.0), section=ts.prepare(SKIN), elements=12),
            "tube": ts.Shell(surface=ts.Cylinder(1.5, 2.0), section=ts.prepare(GRID), elements=20),
        }
    ).prepare(start=ts.Edge.clamped(), end=ts.Edge())


@pytest.mark.parametrize("coupled", [False, True])
def test_all_drawing_and_load_directions_against_complete_resolves(coupled):
    def run(m, case, f=1.0):
        if coupled:
            return m.fourier(orders=range(3)).solve(
                case,
                loads=[ts.LateralForce(force=1e4 * f, at=ts.Joint("base", "tube"))],
                tolerance=1.0e-10,
            )
        return m.solve(case, tolerance=1.0e-10)

    m = fixture()
    r = run(m, CASE)
    keys = (*m.dimensions, "pressure", "delta_temperature", "axial_force") + (
        ("load.0.scale",) if coupled else ()
    )
    g = r.linearize(P, wrt=keys)
    assert g.method == "adjoint" and g.variables == keys and g.responses == tuple(P)
    other = r.linearize(P, wrt=keys, method="direct")
    assert g.residual < 1.0e-9 and other.residual < 1.0e-9
    np.testing.assert_allclose(g.values, [p(r) for p in P.values()], rtol=1.0e-14)
    assert g.direct[0, 0] == 0.0 and g.redistribution[0, 0] != 0.0
    skin = keys.index("tube.skin_thickness")
    assert g.direct[0, skin] != 0.0 and g.direct[1, skin] != 0.0
    assert g.gradient("tip")[keys[skin]] == g.jacobian[0, skin]
    assert isinstance(g.table(), pl.DataFrame)
    assert g.table().height == len(keys) * len(P)
    assert not g.jacobian.flags.writeable and not g.inputs.flags.writeable
    reference = np.where(g.inputs == 0, SKIN.thickness, g.inputs)
    scale = reference[None, :] / g.values[:, None]
    np.testing.assert_allclose(other.jacobian * scale, g.jacobian * scale, rtol=1e-8, atol=1.0e-8)

    def perturbed(k, x, h):
        if k in m.dimensions:
            s = run(m.resize({k: x + h}), CASE)
        elif k.startswith("load"):
            s = run(m, CASE, f=x + h)
        else:
            s = run(m, replace(CASE, **{k: x + h}))
        return np.array([p(s) for p in P.values()])

    for j, k in enumerate(keys):
        x = g.inputs[j]
        h = abs(reference[j]) * 1e-4
        a = (perturbed(k, x, h) - perturbed(k, x, -h)) / (2 * h)
        # A dimensionless comparison remains useful for strains and stresses
        # over very different scales. The finite difference has O(h²) error.
        np.testing.assert_allclose((a - g.jacobian[:, j]) * scale[:, j], 0.0, atol=4e-6, err_msg=k)


@pytest.mark.parametrize("geometry", ["linear", "nonlinear"])
def test_extension_lift_and_exact_strain_response(geometry):
    t = 0.003
    length = 1.9
    material = ts.IsotropicMaterial(70e9, 0.0)
    section = ts.prepare(ts.Skin(thickness=t, material=material))
    model = ts.Assembly(
        {"b": ts.Shell(surface=ts.Cylinder(0.75, length), section=section, elements=8)}
    ).prepare(start=ts.Edge.clamped(), end=ts.Edge(axial=True))
    delta = 0.002
    case = ts.Case(name="stretch", extension=delta)
    for m in (model, model.fourier(orders=(0, 1))):
        r = m.solve(case, geometry=geometry)
        probes = {
            "edge": ts.Probe("b", "axial", u=1.0),
            "s": ts.Probe("b", "strain11", u=0.7),
            "n": ts.Probe("b", "N11", u=0.15),
        }
        g = r.linearize(probes, wrt=["extension", "b.thickness"])
        assert g.method == "direct"
        strain = delta / length
        de = 1 / length
        if geometry == "nonlinear":
            de *= 1 + strain
            strain += 0.5 * strain**2
        np.testing.assert_allclose(g.jacobian[:, 0], [1.0, de, material.E * t * de], rtol=1.0e-9)
        assert g.jacobian[2, 1] == pytest.approx(material.E * strain, rel=1.0e-9)
        assert g.direct[0, 0] == 1.0
        assert g.redistribution[0, 0] == 0.0
        with pytest.raises(ValueError, match="variables"):
            r.linearize(probes, wrt="axial_force")


def test_sphere_pole_and_coupled_ties():
    sphere = ts.Assembly(
        {"s": ts.Shell(surface=ts.Sphere(1.4), section=ts.prepare(SKIN), elements=12)}
    ).prepare()
    case = ts.Case(name="pressure", pressure=2.0e4)
    p = {"k": ts.Probe("s", "curvature22", u=0.0), "e": ts.Probe("s", "strain22", u=1.0)}
    g = sphere.solve(case).linearize(p, wrt="pressure")
    left = sphere.solve(replace(case, pressure=case.pressure - 10))
    right = sphere.solve(replace(case, pressure=case.pressure + 10))
    for name, probe in p.items():
        assert g.gradient(name)["pressure"] == pytest.approx(
            (probe(right) - probe(left)) / 20, rel=1e-6
        )
    # A closed sphere, a localized Fourier load at its equator, and both
    # real phases of the pole tie in the angular projection.
    cap = ts.Shell(
        surface=ts.EllipsoidalHead(radius=1.4, depth=1.4, end="start"),
        section=ts.prepare(SKIN),
        elements=10,
    )
    pair = ts.Assembly(
        {"left": cap, "right": replace(cap, surface=replace(cap.surface, end="end"))}
    )
    hm = pair.prepare().fourier(orders=(0, 2))

    def run(f):
        return hm.solve(
            case, loads=[ts.RingLoad(order=2, at=pair.joints[0], sine=(0.0, 100.0 * f, 0.0))]
        )

    probe = ts.Probe("left", "radial", u=0.6, theta=0.8)
    g = run(1.0).linearize({"rad": probe}, wrt="load.0.scale")
    assert g.jacobian.item() == pytest.approx(
        (probe(run(1.001)) - probe(run(0.999))) / 0.002, rel=1e-6
    )


def test_reject_vanishing_von_mises_and_invalid_inputs():
    model = fixture()
    state = model.solve(ts.Case(name="dry"))
    with pytest.raises(ValueError, match="no unique gradient"):
        state.linearize({"vm": P["eqv"]})
    for wrt in (("pressure",), ("base.nothing",), (), ("axial_force", "axial_force")):
        with pytest.raises(ValueError, match="variables"):
            state.linearize({"tip": P["tip"]}, wrt=wrt)
    with pytest.raises(ValueError, match="named Probe"):
        state.linearize({})
    with pytest.raises(ValueError, match="method"):
        state.linearize(P, method="unknown")
