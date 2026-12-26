"""Work and enclosed volume at a parallel face, independent of the section offset."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts
from tensyl.shells.element.kinematics import measures

E = 69e9
NU = 0.31
T = 0.006
R = 1.5
WALL = ts.prepare(ts.Skin(material=ts.IsotropicMaterial(E, NU, density=2700), thickness=T))


def part(surface):
    return ts.Shell(surface=surface, section=WALL, elements=16)


@pytest.mark.parametrize("z", [-0.03, 0.01])
def test_parallel_volume_of_hemispheres_and_cylinder(z):
    shell = ts.Assembly(
        {
            "a": part(ts.EllipsoidalHead(radius=R, depth=R, end="start")),
            "b": part(ts.Cylinder(R, 4)),
            "c": part(ts.EllipsoidalHead(radius=R, depth=R, end="end")),
        },
        pressure_offset=z,
    )

    def volume(r):
        return 4 * np.pi * r**3 / 3 + 4 * np.pi * r * r

    assert shell.volume == pytest.approx(volume(R), rel=5e-14)
    assert shell.pressure_volume == pytest.approx(volume(R + z), rel=5e-14)
    assert shell.mass == replace(shell, pressure_offset=0).mass


def test_invalid_faces_and_tilted_closures():
    with pytest.raises(ValueError, match="curvature center"):
        ts.Assembly({"s": part(ts.Sphere(R))}, pressure_offset=-R)
    with pytest.raises(ValueError, match="curvature center"):
        ts.Assembly(
            {"s": part(ts.EllipsoidalHead(radius=2, depth=0.1, end="end"))}, pressure_offset=-0.006
        )
    with pytest.raises(ValueError, match="axial tangent"):
        ts.Assembly({"s": part(ts.ConicalFrustum(1, 2, 4))}, pressure_offset=0.01)


def test_lobed_extrusion_against_independent_area_and_perimeter():
    # A lobed extrusion r=R+a cos(nθ). Its outer parallel cross section
    # has area A+z*perimeter+πz² for offsets before any cusp.
    quad = pytest.importorskip("scipy.integrate").quad

    a, n, z, e = 0.02, 5, -0.01, 0.001
    x = np.linspace(0, 2 * np.pi, 257, endpoint=False)
    field = np.zeros((len(x), 6, 3))
    field[:, 0, 1] = a * np.cos(n * x)
    field[:, 1, 0] = e
    field[:, 3, 1] = -a * n * np.sin(n * x)
    field[:, 5, 1] = -a * n * n * np.cos(n * x)
    dv = measures(field, np.array([R, 1.0, 0.0, 0.0, z]))[1]
    perimeter = (
        n
        * quad(
            lambda y: np.hypot(R + a * np.cos(n * y), a * n * np.sin(n * y)),
            0,
            2 * np.pi / n,
            epsabs=1e-13,
            epsrel=1e-13,
        )[0]
    )
    final = (1 + e) * (np.pi * (R**2 + a * a / 2) + z * perimeter + np.pi * z * z)
    assert 2 * np.pi * R * np.mean(dv) == pytest.approx(final - np.pi * (R + z) ** 2, abs=1e-14)


def test_loaded_sphere_by_single_parameter_energy_and_pressure_derivative():
    pytest.importorskip("numba")
    from scipy.optimize import brentq

    z, p = -0.015, 250000.0
    m = ts.Assembly({"s": part(ts.Sphere(R))}, pressure_offset=z).prepare()
    case = ts.Case(name="fill", pressure=p)

    def equation(a):
        # Equal biaxial dilation a=w/R, Green strain a+a²/2 and
        # curvature change a/R. Differentiate total energy w.r.t. w.
        force = 2 * E * T / (1 - NU) * ((a + a * a / 2) * (1 + a) / R + T * T * a / (12 * R**3))
        return force - p * (1 + a + z / R) ** 2

    w = R * brentq(equation, 0, 0.01, xtol=1e-16)
    r = m.solve(case, tolerance=1e-10)
    assert float(r.at("s", u=0.5).radial) == pytest.approx(w, rel=2e-9)
    assert r.volume_change() == pytest.approx(
        4 * np.pi / 3 * ((R + w + z) ** 3 - (R + z) ** 3), rel=2e-9
    )
    q = ts.Probe("s", "radial", u=0.5)
    grad = r.linearize({"w": q}, wrt="pressure").jacobian.item()
    h = 25
    fd = (q(m.solve(replace(case, pressure=p + h))) - q(m.solve(replace(case, pressure=p - h)))) / (
        2 * h
    )
    assert grad == pytest.approx(fd, rel=2e-7)
    linear = m.solve(case, geometry="linear")
    assert linear.volume_change() == pytest.approx(4 * np.pi * (R + z) ** 2 * q(linear), rel=1e-8)
    assert r.stability(orders=range(5)).positive_definite


def test_cap_thrust_and_coupled_and_batch_use_the_same_volume():
    pytest.importorskip("numba")
    z, p = -0.015, 24000.0
    s = ts.Assembly({"wall": part(ts.Cylinder(R, 4))}, pressure_offset=z)
    hold = ts.Edge.clamped()
    with pytest.raises(ValueError, match="rotation"):
        s.prepare(start=hold, end=ts.Edge())
    base = s.prepare(start=hold, end=hold)
    assert (
        base.refine(2).assembly.pressure_offset
        == base.resize({"wall.thickness": 0.01}).assembly.pressure_offset
        == z
    )
    zero = base.solve(ts.Case(name="unsealed"))
    with pytest.raises(ValueError, match="sealed"):
        zero.volume_change()
    case = ts.Case(name="end", pressure=p, caps=True)
    # With zero Poisson ratio there is no axial elastic reaction in
    # geometrically linear response. The support carries the whole thrust.
    nu0 = ts.prepare(ts.Skin(material=ts.IsotropicMaterial(E, 0.0), thickness=T))
    state = base.with_sections({"wall": nu0}).solve(case, geometry="linear")
    assert state.reactions[1, 0] == pytest.approx(-np.pi * (R + z) ** 2 * p, rel=1e-12)
    r = base.solve(case)
    q = ts.Probe("wall", "radial", u=0.5)
    coupled = base.fourier(orders=(0, 2)).solve(case)
    assert coupled.volume_change() == pytest.approx(r.volume_change(), rel=1e-10)
    assert q(coupled) == pytest.approx(q(r), rel=1e-10)
    assert isinstance(WALL.wall, ts.Skin)
    sweep = base.designs({"wall": ts.SkinSweep(WALL.wall, thickness=[0.006, 0.007])})
    table = sweep.solve(case, probes={"w": q}, orders=range(6))
    assert table["w"][0] == pytest.approx(q(r), rel=1e-9)


def test_study_reports_reference_and_fluid_volumes():
    pytest.importorskip("numba")
    from tensyl import study

    data = study.parse(study.example("tank")).model_dump()
    data["pressure_offset"] = -0.0015
    data["jobs"] = {"service": data["jobs"]["service"]}
    for part_ in data["parts"]:
        part_["elements"] = 10
    output = study.run(study.parse(data))
    report = output.report
    assert report["status"] == "computed"
    geometry = report["assembly"]
    assert geometry["pressure_offset"] == -0.0015
    assert geometry["pressure_volume"] < geometry["volume"]
    assert report["jobs"]["service"]["volume_change"] > 0
