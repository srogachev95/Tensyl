"""Check matrix-free Newton and its adjoints on the same physical equations."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
AL = ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23.0e-6)
GRID = ts.prepare(
    ts.Orthogrid(
        material=AL,
        skin_thickness=0.003,
        total_height=0.022,
        side="inward",
        stringers=ts.Ribs(width=0.003, pitch=0.1),
        rings=ts.Ribs(width=0.003, pitch=0.15),
    )
)
SHEET = ts.prepare(ts.Skin(material=AL, thickness=0.006, offset=-0.0015))
LAND = ts.Land(section=SHEET, width=0.12, angle=0.13, count=3)
FILL = ts.Case(name="filled", pressure=30000, caps=True, delta_temperature=-15, axial_force=-20000)
RING = ts.RingLoad(order=2, cosine=(0, 820, 0), sine=(0, 40, 300), at=ts.Joint("a", "b"))


def model():
    base = ts.Assembly(
        {
            "a": ts.Shell(surface=ts.Cylinder(1.5, 1), section=SHEET, elements=6),
            "b": ts.Shell(surface=ts.Cylinder(1.5, 3), section=GRID, elements=12),
        }
    ).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    return base.with_regions({"b": (LAND,)}).fourier(orders=range(6))


@pytest.mark.parametrize("geometry", ["linear", "nonlinear"])
def test_matrix_free_thermal_joint_equilibrium_and_adjoint(geometry):
    shell = model()
    args = dict(
        loads=[RING], geometry=geometry, tolerance=1e-10, steps=1 if geometry == "linear" else 2
    )
    r = shell.solve(FILL, solver="krylov", **args)
    assert r.products > 0 and r.residual <= 1.0e-10 and r.solver == "krylov"
    assert r._tangent is None
    layout = shell._layout(FILL)
    assert set(vars(layout.band)).isdisjoint({"_triangle", "bins", "mask"})
    targets = {
        "F": ts.Probe("b", "N11", theta=0.13, u=0.5),
        "rib": ts.Probe("b", "axial_stress", u=0.1, theta=0.34, member="ring", fiber="inward"),
    }
    keys = ("pressure", "b.land.width", "b.land.offset", "load.0.scale", "b.skin_thickness")
    a = r.linearize(targets, wrt=keys)
    assert set(vars(layout.band)).isdisjoint({"_triangle", "bins", "mask"})
    exact = shell.solve(FILL, **args)
    assert exact.solver == "direct" and exact.products == 0
    assert "bins" in vars(layout.band)
    assert r.volume_change() == pytest.approx(exact.volume_change(), rel=1e-9)
    np.testing.assert_allclose(r._q, exact._q, rtol=1.0e-7, atol=1.0e-11)
    np.testing.assert_allclose(r.reactions, exact.reactions, rtol=2.0e-6, atol=1.0e-5)
    g = exact.linearize(targets, wrt=keys)
    assert a.residual < 1.0e-8
    np.testing.assert_allclose(
        (g.jacobian - a.jacobian) * g.inputs / g.values[:, None], 0.0, atol=1.0e-7
    )
    if geometry == "linear":
        assert r.positive_definite
    else:
        assert r.positive_definite is None
        assert a.table()["positive_definite"].null_count() == len(targets) * len(keys)
        assert "equilibrium_tangent_unchecked" in r.strength()["diagnostic"][0]
        assert r.stability(orders=range(6)).ratio == pytest.approx(
            exact.stability(orders=range(6)).ratio, rel=1.0e-7
        )


def test_pole_ties_and_full_uncached_direction(monkeypatch):
    from tensyl.shells.system import action as tangent_action

    monkeypatch.setattr(tangent_action, "_MAX_BYTES", 0)
    nose = ts.Shell(
        surface=ts.EllipsoidalHead(radius=1.5, depth=1.0, end="start"), section=SHEET, elements=12
    )
    base = ts.Assembly({"nose": nose}).prepare(
        end=ts.Edge(axial=True, rotation=True, circumferential=True)
    )
    shell = base.with_regions({"nose": (ts.Land(section=GRID, span=0.16, count=2),)}).fourier(
        orders=range(4)
    )
    case = ts.Case(name="cap", pressure=5000, caps=True)
    loads = [ts.RingLoad(order=2, cosine=(0, 300, 0))]
    a = shell.solve(case, loads=loads)
    for prior in (base.solve(case), a):
        b = shell.solve(case, solver="krylov", loads=loads, initial=prior, tolerance=1.0e-9)
        assert b.residual <= 1.0e-9
        np.testing.assert_allclose(b._q, a._q, atol=1.0e-10, rtol=3.0e-7)
    with pytest.raises(ValueError, match="solver"):
        shell.solve(case, solver="typo")  # ty: ignore[invalid-argument-type]


def test_sampled_instability_uses_the_same_wider_trial_space(monkeypatch):
    from tensyl.shells.analysis.matrix_free import CoupledTangent

    solves = []
    minimum = CoupledTangent.minimum

    def measure(self, **options):
        result = minimum(self, **options)
        solves.append(result)
        return result

    monkeypatch.setattr(CoupledTangent, "minimum", measure)
    tube = ts.Shell(
        surface=ts.Cylinder(2.0, 16.0),
        section=ts.prepare(ts.Skin(material=AL, thickness=0.01)),
        elements=12,
    )
    shell = (
        ts.Assembly({"wall": tube})
        .prepare(start=ts.Edge.clamped(), end=ts.Edge())
        .fourier(orders=(0, 2))
    )
    vacuum = ts.Case(name="vacuum", pressure=-12000.0, caps=True)

    def scan(solver):
        return shell.buckling(
            vacuum, solver=solver, orders=range(9), intervals=2, rtol=0.005, tolerance=1.0e-8
        )

    direct = scan("direct")
    assert len(solves) == 2
    assert solves[0] is direct.lower_check and solves[1] is direct.upper_check
    assert direct.status == "bracketed"
    assert len(solves) == 2
    history = direct.samples
    assert len(history) == len(solves) > 2
    assert direct.samples == history and len(solves) == len(history)
    for sample in history:
        assert (sample.ratio > 0) == (sample.factor <= direct.lower)
    r = scan("krylov")
    assert r.factor == direct.factor and r.status == "bracketed"
    assert r.upper_check is not None and direct.upper_check is not None
    assert r.upper_check.dominant_order == direct.upper_check.dominant_order
    assert r.lower_state.solver == "krylov"


def test_study_keeps_unknown_tangent_distinct_from_loss():
    from tensyl import study

    data = study.parse(study.example("bend")).model_dump()
    job = data["jobs"]["combined"]
    job["solver"] = "krylov"
    job["stability"] = None
    r = study.run(study.parse(data)).report
    result = r["jobs"]["combined"]
    assert result["status"] == "computed"
    assert result["solver"] == "krylov" and result["products"] > 0
    assert result["equilibrium_positive"] is None
    assert result["derivatives"][0]["positive_definite"] is None
    t = study.parse(study.example("tank")).model_dump()
    t["jobs"]["vacuum"]["solver"] = "krylov"
    with pytest.raises(ValueError, match="coupled"):
        study.prepare(study.parse(t))


def test_automatic_noncyclic_screen_counts_samples_without_solving_their_modes(monkeypatch):
    from tensyl.shells.analysis.matrix_free import CoupledTangent

    solves = []
    minimum = CoupledTangent.minimum

    def measure(self, **options):
        solves.append(self.orders)
        return minimum(self, **options)

    monkeypatch.setattr(CoupledTangent, "minimum", measure)
    tube = ts.Shell(surface=ts.Cylinder(1.0, 2.0), section=SHEET, elements=4)
    base = ts.Assembly({"wall": tube}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    load = ts.Case(name="compression", axial_force=-1e5)
    bias = ts.Case(name="bias")
    preload = ts.RingLoad(order=1, cosine=(0, 100, 0))
    control = ts.Accuracy(max_order=4)
    result = base.buckling(
        load,
        preload=bias,
        preload_loads=[preload],
        accuracy=control,
        intervals=2,
        required_factor=0.5,
    )
    assert result.status == "no_loss_sampled"
    assert len(solves) == len(result.convergence.history) == 2
    for level, count in zip(result.convergence.history, (3, 5), strict=True):
        assert level["sample_count"] == count
        assert level["families"] == [
            dict(factor=factor, ratios=[]) for factor in np.linspace(0, 0.5, count)
        ]
    assert len(result.samples) == result.sample_count == 5
    assert len(solves) == 6
    solves.clear()
    assert isinstance(SHEET.wall, ts.Skin)
    sweep = base.designs({"wall": ts.SkinSweep(SHEET.wall, thickness=[0.006])})
    out = sweep.progressive(
        bias, test=load, levels=[control], loads={"bias": [preload]}, intervals=2, required=0.5
    )
    assert out.history["samples"].to_list() == [5]
    assert len(solves) == 2
