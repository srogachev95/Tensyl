"""Local surface fixtures. All dimensions are in SI."""

import numpy as np
import pytest

from tensyl.study.drawing import Drawing

pytest.importorskip("numba")


def barrel(**changes):
    part = dict(surface=dict(kind="cylinder", length=2.0, radius=1.0), wall="sheet", elements=2)
    data = dict(
        format="tensyl.study/v2",
        id="test",
        units="SI",
        angles=8,
        parts={"tube": part},
        materials={
            "alloy": dict(
                properties=dict(E=70e9, nu=0.3, density=2700.0, alpha=1e-5),
                limits={"yield": 120e6},
                conductivity=20.0,
            )
        },
        walls={"sheet": dict(layers=[dict(kind="sheet", material="alloy", thickness=0.01)])},
        supports={"tube.start": "clamped"},
        actions={"pull": dict(at="tube.end", components=[1000.0, 0.0, 0.0, 0.0], measure="total")},
        cases={"pull": dict(geometry="linear", actions={"pull": 1.0})},
    )
    return Drawing.model_validate(data | changes)


def test_barrel():
    spec = barrel(
        temperatures={
            "map": dict(
                conduct=True,
                boundaries={
                    "low": dict(part="tube", start=0.0, end=0.0, value=100.0),
                    "high": dict(part="tube", start=1.0, end=1.0, value=200.0),
                },
            )
        }
    )
    m = spec.prepare()
    assert m.area["tube"] == pytest.approx(4 * np.pi)
    field = m.temperature("map")
    assert min(field.nodal) == 100.0
    assert field.nodal[m.nodes["tube", 1, 0]] == pytest.approx(150.0)
    assert field.heat.sum() == pytest.approx(0.0, abs=1e-10)
    assert field.heat[field.heat > 0].sum() == pytest.approx(2 * np.pi * 0.2 * 50.0)
    s = m.sections.prepare(field.values)
    assert s.mass == pytest.approx(4 * np.pi * 27)
    target = np.zeros_like(s.offset)
    strain = (field.values - spec.reference_temperature) * 1e-5
    target[:, :2] = (strain + 0.5 * strain**2)[:, None]
    target[:, 4] = strain
    np.testing.assert_allclose((s.abd @ target[..., None])[..., 0], s.offset, atol=1e-8)
    result, _ = s.recover(target)
    assert result["peak"]["stress"] < 1e-6


@pytest.mark.parametrize("kind", ["window", "rounded", "circle", "curve"])
def test_unsupported_opening_is_never_filled(kind):
    part = barrel().parts["tube"].model_dump()
    part["openings"] = {"ports": dict(kind=kind, start=0.3, end=0.5, span=np.pi / 18, count=4)}
    with pytest.raises(ValueError, match="openings"):
        barrel(parts={"tube": part})


def joint(n=8, elements=2):
    a = barrel().parts["tube"].model_dump()
    a["surface"]["length"] = 1.0
    a["elements"] = elements
    return barrel(
        parts={"a": a, "b": a},
        rings={
            "rim": dict(
                sides=["a.end", "b.start"],
            )
        },
        supports={"a.start": "clamped"},
        angles=n,
        actions={
            "pull": dict(at="b.end", components=[1000.0, 0.0, 0.0, 0.0], measure="total"),
            "bend": dict(
                at="b.end",
                components=[800.0 / (2 * np.pi), 0.0, 0.0, 0.0],
                order=1,
                measure="per_radian",
            ),
        },
    )


def test_motion():
    m = joint().prepare()
    e = m.engine
    for load in ({"pull": 1}, {"pull": 1, "bend": 1}):
        e.control(load, {}, m.temperature(None))
        q, K, r = e.equilibrium(np.zeros(e.coordinates.size), True)
        assert r < 1e-8
        a = e.connections(q)["b.start"]
        axial = [v["force"][0] for v in a["arcs"]]
        assert axial == pytest.approx([1000], abs=0.001)
        assert all(abs(row["relative"][0]) < 1e-11 for row in a["samples"])


def test_history_replay(tmp_path):
    from tensyl import study

    d = barrel(
        cases={
            "root": dict(actions={"pull": 0.1}, steps=2),
            "up": dict(parent="root", actions={"pull": 1.0}, stability=True),
            "down": dict(parent="root", actions={"pull": 0.0}),
        },
        probes={"rim": "tube.end"},
    )
    target = tmp_path / "spec.yaml"
    target.write_text(d.yaml())
    m = study.prepare(study.read(target))
    first = m.solve("root")
    assert first.report["status"] == "computed", first.report
    prior = first.checkpoint
    q = prior.q.copy()
    child = m.solve("up", restart=prior)
    assert child.report["status"] == "computed", child.report
    assert child.report["history"][-1]["work_ratio"] > 0
    assert len(child.report["history"]) == 3
    down = m.solve("down", restart=prior)
    assert np.linalg.norm(down.checkpoint.q) < 1e-10
    np.testing.assert_array_equal(prior.q, q)
    run = study.run(study.parse(d.model_dump_json(), syntax="json"), jobs="up")
    np.testing.assert_allclose(run.objects["up"].checkpoint.q, child.checkpoint.q)
    assert run.write_html(tmp_path / "report.html").exists()


def test_dimensions_and_load_measure():
    from tensyl import study

    data = barrel().model_dump()
    data["walls"]["heavy"] = dict(layers=[dict(kind="sheet", material="alloy", thickness=0.015)])
    data["parts"]["tube"].update(
        features={
            "mount": dict(relative_to="end", value=-0.2),
            "left": dict(relative_to="mount", value=-0.05),
            "right": dict(relative_to="mount", value=0.05),
        },
        bands={"band": dict(start="left", end="right", wall="heavy")},
    )
    data["actions"]["pull"]["at"] = "tube.mount"
    d = study.parse(data)
    for length in (2.0, 2.4):
        d.parts["tube"].surface.length = length
        m = study.parse(d.yaml()).prepare()
        for key, delta in (("mount", 0.2), ("left", 0.25), ("right", 0.15)):
            assert m.validate()["stations"]["tube"][key]["distance"] == pytest.approx(
                length - delta
            )
        result = m.solve("pull")
        assert result.report["status"] == "computed"
        assert m.sections.mass == pytest.approx(2700 * 2 * np.pi * (length * 0.01 + 0.0005))
    data["parts"]["tube"]["features"]["mount"]["relative_to"] = "left"
    with pytest.raises(ValueError, match="Cyclic"):
        study.parse(data).prepare()


def test_prediction():
    m = barrel(
        cases={"test": dict(actions={"pull": -1000.0}, geometry="linear", buckling=True)}
    ).prepare()
    result = m.solve("test")
    assert result.report["prediction"]["factor"] > 0


def test_thermal_joint_series():
    data = joint().model_dump()
    data.update(
        thermal_joints={
            "contact": dict(sides=["a.end", "b.start"], arcs={"whole": dict(conductance=0.2)})
        },
        temperatures={
            "case": dict(
                conduct=True,
                boundaries={
                    "x": dict(part="a", start=0.0, end=0.0, value=100.0),
                    "y": dict(part="b", start=1.0, end=1.0, value=200.0),
                },
            )
        },
    )
    m = Drawing.model_validate(data).prepare()
    field = m.temperature("case")
    assert field.nodal[m.nodes["a", 2, 0]] == pytest.approx(100.0 + 100.0 / 3)
    assert field.nodal[m.nodes["b", 0, 0]] == pytest.approx(200.0 - 100.0 / 3)
    data["thermal_joints"] = {}
    data["temperatures"]["case"]["boundaries"].pop("x")
    with pytest.raises(ValueError, match="component"):
        Drawing.model_validate(data).prepare().temperature("case")


def test_surface_maps_and_variable_properties():
    points = [
        [x, np.cos(t), np.sin(t), 100.0 + x * 50]
        for x in (0.0, 2.0)
        for t in np.arange(8) * np.pi / 4
    ]
    data = barrel(
        temperatures={"map": dict(boundaries={"a": dict(part="tube", xyzt=points)})}
    ).model_dump()
    data["materials"]["alloy"]["properties"].update(
        E=[[100.0, 75e9], [300.0, 70e9]], alpha=[[100.0, 1e-5], [300.0, 2e-5]]
    )
    m = Drawing.model_validate(data).prepare()
    f = m.temperature("map")
    np.testing.assert_allclose(f.values, 100 + 100 * m.u)
    a = m.sections.prepare(f.values)
    assert a.abd[0, 0, 0] > a.abd[-1, 0, 0]
    data["temperatures"]["map"]["boundaries"]["a"]["xyzt"].append([0.0, 1.0, 0.0, 44.0])
    with pytest.raises(ValueError, match="seam"):
        Drawing.model_validate(data).prepare().temperature("map")


def test_laminate():
    d = barrel().model_dump()
    d["materials"]["carbon"] = dict(
        kind="ply",
        properties=dict(
            E1=130e9,
            E2=9e9,
            G12=5e9,
            G13=5e9,
            G23=3e9,
            nu12=0.25,
            alpha1=-1e-6,
            alpha2=20e-6,
            density=1500.0,
        ),
        limits=dict(Xt=1e9, Xc=900e6, Yt=30e6, Yc=120e6, S=50e6),
    )
    d["walls"]["sheet"] = dict(
        layers=[
            dict(kind="sheet", material="carbon", angle=t, thickness=0.001)
            for t in (0.0, np.pi / 2)
        ],
    )
    m = Drawing.model_validate(d).prepare()
    sect = m.sections.prepare(np.full(len(m.u), 170.0))
    strength, _ = sect.recover(np.zeros_like(sect.offset))
    assert strength["governing"]["ratio"] > 0
    assert strength["unverified_curvature"] == ["sheet"]


def test_cubic_area():
    d = barrel().model_dump()
    d["parts"]["tube"].update(
        surface=dict(kind="cubic", points=[[0.0, 1.0], [0.5, 1.0], [1.0, 1.0], [2.0, 1.0]]),
    )
    m = Drawing.model_validate(d).prepare()
    assert m.area["tube"] == pytest.approx(4 * np.pi)


def test_restrained_temperature_derivative_and_checkpoint():
    from tensyl.study.drawing.history import Path

    d = barrel(
        cases={
            "cold": dict(temperature="cold", steps=2),
            "test": dict(parent="cold", actions={"pull": 2.0}),
        },
        temperatures={"cold": dict(boundaries={"wall": dict(part="tube", value=100.0)})},
    )
    d.reference_temperature = 300.0
    d.materials["alloy"].properties["E"] = [[100.0, 75e9], [300.0, 70e9]]
    model = d.prepare()
    q = np.zeros(model.engine.coordinates.size)
    path = Path(model, "cold", None)
    one = path.derivative(q, 1.0)
    np.testing.assert_allclose(one, path.derivative(q, 1.0, h=1e-4), rtol=1e-6, atol=0.002)
    root = model.solve("cold")
    checkpoint = model.restore(root.checkpoint.json())
    root.report["history"][0]["case"] = "external edit"
    assert checkpoint.samples[0]["case"] == "cold"
    with pytest.raises(ValueError):
        checkpoint.q.setflags(write=True)
    child = model.solve("test", restart=checkpoint)
    assert child.checkpoint.temperature == "cold"
    with pytest.raises(ValueError, match="Incompatible"):
        barrel().prepare().restore(checkpoint.json())


def test_continuous_spring_traction_and_offset_tangent():
    data = joint().model_dump()
    data["parts"]["b"]["surface"]["radius"] = 0.97
    data["rings"]["rim"]["attachments"]["b.start"] = {
        "flex": dict(kind="elastic", stiffness=[1e9, 2e9, 3e9, 1e6]),
    }
    model = Drawing.model_validate(data).prepare()
    result = model.solve("pull")
    out = result.report["connections"]["b.start"]
    assert sum(row["force"][0] for row in out["arcs"]) == pytest.approx(1000.0)
    for row in out["samples"]:
        assert row["arc"] == "flex"
        assert row["traction"][0] == pytest.approx(1e9 * row["slip"][0])
    e = model.engine
    q = result.checkpoint.q
    direction = np.random.default_rng(17).normal(size=len(q))
    f, K = e.evaluate(q)
    h = 1e-8
    diff = (e.evaluate(q + h * direction)[0] - e.evaluate(q - h * direction)[0]) / (2 * h)
    assert np.linalg.norm(diff - K @ direction) < 1e-6 * np.linalg.norm(diff)


def test_graded_joint_asymmetric_reference():
    m = joint(n=16, elements=4)
    m.edge_levels = 2
    m.cases["pull"].actions["bend"] = 1.0
    r = m.prepare().solve("pull")
    assert r.report["reactions"]["a.start"][0] == pytest.approx(-1000.0)
    assert abs(r.report["connections"]["b.start"]["samples"][0]["relative"][0]) < 1e-11


def test_rigid_motion_and_uniform_dilation():
    from scipy.spatial.transform import Rotation

    from tensyl.shells.element.kinematics import measures
    from tensyl.study.drawing.basis import frame

    data = barrel().model_dump()
    data.update(supports={}, cases={}, actions={})
    for surface in (
        dict(kind="sphere", radius=1.0),
        dict(kind="head", radius=2.0, depth=0.8, end="end"),
        dict(kind="cubic", points=[[0.0, 1.0], [0.3, 0.9], [0.7, 0.8], [1.0, 1.0]]),
    ):
        data["parts"]["tube"]["surface"] = surface
        m = Drawing.model_validate(data).prepare()
        e = m.engine
        coords = np.empty((len(m.nodes), 4, 3))
        for (k, i, j), index in m.nodes.items():
            g = m.profiles[k](m.bounds[k][i])
            R = frame(m.theta[j])
            coords[index] = [
                g.x * R[0] + g.radius * R[1],
                g.radius * R[2],
                g.tangent @ R[:2],
                g.tangent[1] * R[2],
            ]
        for stretch in (1.0, 1.0005):
            H = stretch * Rotation.from_rotvec([0.15, -0.4, 0.5]).as_matrix() - np.eye(3)
            raw = (coords @ H.T).ravel()
            v = np.einsum("pij,pj->pi", e.B, raw[e.indices[m.cell]]).reshape(-1, 6, 3)
            strains = measures(v, m.reference)[0]
            target = np.zeros_like(strains)
            target[:, :2] = (stretch**2 - 1) / 2
            target[:, 3] = (1 - stretch) * m.reference[:, 3]
            target[:, 4] = (stretch - 1) * m.reference[:, 1] / m.reference[:, 0]
            np.testing.assert_allclose(strains, target, atol=1e-10)


@pytest.mark.parametrize(
    "laws",
    [
        {},
        {"a": {}, "b": {}},
        {"pads": dict(kind="tied", span=np.deg2rad(80), angle=np.pi / 4, count=4)},
        {"gap": dict(kind="free")},
    ],
)
def test_unsupported_joint_is_never_tied(laws):
    data = joint().model_dump()
    data["rings"]["rim"]["attachments"]["b.start"] = laws
    with pytest.raises(ValueError, match="attachments"):
        Drawing.model_validate(data)


def test_graded_field_and_worst_history_location():
    d = barrel()
    d.materials["alloy"].limits["yield"] = [[90.0, 10e6], [300.0, 300e6]]
    m = d.prepare()
    T = np.where(m.u < 0.5, 100.0, 300.0)
    s = m.sections.prepare(T)
    eps = s.shift.copy()
    eps[:, :2] += ((T - d.reference_temperature) * 1e-5)[:, None]
    eps[:, 0] += np.where(T == 100.0, 0.0005, 0.002)
    result, _ = s.recover(eps)
    assert result["peak"]["temperature"] == 300.0
    assert result["governing"]["temperature"] == 100.0


def test_variable_conductivity_and_fixed_temperature_reproduction():
    d = barrel(
        temperatures={
            "map": dict(
                conduct=True,
                boundaries={
                    "low": dict(part="tube", start=0.0, end=0.0, value=100.0),
                    "high": dict(part="tube", start=1.0, end=1.0, value=200.0),
                },
            )
        }
    )
    d.materials["alloy"].conductivity = [[100.0, 10.0], [200.0, 20.0]]
    m = d.prepare()
    f = m.temperature("map")
    assert f.iterations > 2
    assert f.nodal[m.nodes["tube", 1, 0]] == pytest.approx(np.sqrt(25000.0))
    assert f.heat.sum() == pytest.approx(0.0, abs=1e-8)


def test_dead_pressure_and_wall_mass():
    data = barrel().model_dump()
    data["surface_loads"] = dict(
        pressure=dict(part="tube", kind="normal_pressure", value=1000.0),
        inertia=dict(part="tube", kind="axial_acceleration", value=1.0),
    )
    data["cases"]["pull"]["actions"] = {"pressure": 1.0, "inertia": 1.0}
    m = Drawing.model_validate(data).prepare()
    result = m.solve("pull")
    f = result.report["reactions"]["tube.start"]
    np.testing.assert_allclose(f, [27 * 4 * np.pi, 0, 0], atol=1e-6)
    data["cavities"] = {"invalid": ["tube"]}
    with pytest.raises(ValueError, match="Open"):
        Drawing.model_validate(data).prepare()


def test_offsets_follow_finite_rigid_rotation():
    from tensyl.study.drawing.basis import frame
    from tensyl.study.drawing.junctions import Coordinates

    data = joint().model_dump()
    data["parts"]["b"]["surface"]["radius"] = 0.95
    m = Drawing.model_validate(data).prepare()
    c = Coordinates(m)
    q = np.zeros(c.size)
    angle = 0.48
    C = frame(angle).T - np.eye(3)
    for j, ids in enumerate(c.lines["rim"]):
        q[ids[:6]] = (frame(m.theta[j])[1:] @ C.T).ravel()
    raw, _ = c.apply(q)
    for j, (node, _) in c.raw["b.start"].items():
        expected = 0.95 * frame(m.theta[j])[1:] @ C.T
        np.testing.assert_allclose(raw.reshape(-1, 4, 3)[node, :2], expected, atol=1e-12)


def test_packaged_common_dome_and_taper():
    from tensyl import study

    for name in ("interstage", "taper"):
        d = study.parse(study.example(name))
        restored = study.parse(d.model_dump_json(), syntax="json")
        assert study.parse(d.yaml()) == restored
        m = restored.prepare()
        if name == "interstage":
            assert m.faces["aft"]["common"] == -m.faces["forward"]["common"]
            assert m.temperature("cold").iterations > 0
        else:
            assert m.sections.build(
                "grid", m.sections.dimensions("grid", 0.3, 0.7), m.sections.ref
            )[0].dimensions["stringer_pitch"] == pytest.approx(2 * np.pi * 0.7 / 48)
            result = m.solve("cooldown")
            assert result.report["events"][0]["kind"] == "allowable"


def test_unanchored_heat_case_leaves_independent_mechanics_available():
    from tensyl import study

    d = barrel(
        temperatures={"bad": dict(conduct=True, boundaries={})},
        cases={
            "heat": dict(temperature="bad"),
            "mechanical": dict(geometry="linear", actions={"pull": 1.0}),
        },
    )
    run = study.run(d)
    assert run.report["status"] == "partial"
    assert run.report["jobs"]["mechanical"]["status"] == "computed"
    assert run.report["jobs"]["heat"]["status"] == "unresolved"
    assert run.objects["heat"].checkpoint is None


def test_strength_and_thermal_coverage_at_distinct_parts():
    data = joint().model_dump()
    data["temperatures"] = {
        "separate": dict(
            boundaries={"aft": dict(part="a", value=115.0), "fore": dict(part="b", value=98.0)}
        )
    }
    data["materials"]["alloy"]["limits"]["yield"] = [[110.0, 200e6], [300.0, 100e6]]
    model = Drawing.model_validate(data).prepare()
    field = model.temperature("separate")
    assert field.nodal[model.nodes["a", 2, 0]] == 115.0
    assert field.nodal[model.nodes["b", 0, 0]] == 98.0
    sec = model.sections.prepare(field.values)
    strength, _ = sec.recover(np.zeros_like(sec.offset))
    assert strength["coverage"] == "partial"
    assert strength["missing"] == ["alloy.yield"]


def test_barrel_heat_flux():
    data = barrel(
        temperatures={
            "fill": dict(
                conduct=True,
                boundaries={
                    "hot": dict(part="tube", start=0.0, end=0.0, value=200.0),
                    "cold": dict(part="tube", start=1.0, end=1.0, value=100.0),
                },
            )
        }
    ).model_dump()
    model = Drawing.model_validate(data).prepare()
    field = model.temperature("fill")
    assert abs(field.heat.sum()) < 1e-9
    assert field.heat[field.heat > 1e-9].sum() == pytest.approx(0.2 * 2 * np.pi * 50)
    assert model.area["tube"] == pytest.approx(4 * np.pi)


def test_every_dimension_follows_the_station():
    def slope(x):
        return [[0.0, x], [1.0, 3 * x]]

    layers = [
        dict(
            kind="grid",
            material="alloy",
            height=slope(0.01),
            ribs=[
                dict(name="axial", count=100, width=slope(0.002), GJ=slope(1.0)),
                dict(name="hoop", pitch=slope(0.08), width=slope(0.001), angle=np.pi / 2),
            ],
        ),
        dict(kind="sheet", material="alloy", thickness=slope(0.003)),
        dict(kind="core", thickness=slope(0.009), G13=1e8, G23=1e7, density=100.0),
        dict(kind="sheet", material="alloy", thickness=slope(0.002)),
    ]
    d = barrel(walls={"sheet": dict(layers=layers, datum="middle", offset=slope(-0.01))})
    model = d.prepare()
    dims = model.sections.dimensions("sheet", 0.5, 1.0)
    np.testing.assert_allclose(
        dims, [-0.02, 0.02, 0.004, 2 * np.pi / 100, 2.0, 0.002, 0.16, 0.006, 0.018, 0.004]
    )
    wall, *_ = model.sections.build("sheet", dims, d.reference_temperature)
    assert wall.height == pytest.approx(0.048)
    assert model.sections.build("sheet", dims, d.reference_temperature)[0] is wall
    np.testing.assert_allclose(
        model.sections.conductance("sheet", 0.5, 1.0, d.reference_temperature),
        20 * np.diag([0.010 + 0.020 * 0.004 / (2 * np.pi / 100), 0.010 + 0.020 * 0.002 / 0.16]),
        atol=1e-14,
    )


def test_cubic_knots_share_geometry_load_and_end_work_with_the_common_shell():
    import tensyl as ts

    spec = barrel().model_dump()
    spec["parts"]["tube"].update(
        surface=dict(
            kind="cubic",
            points=[[0, 1], [0.4, 0.9], [0.75, 0.92], [1, 1], [1.25, 1.08], [1.6, 1.1], [2, 1]],
        ),
        elements=8,
    )
    legacy = Drawing.model_validate(spec).prepare()
    profile = legacy.profiles["tube"]
    wall = ts.Wall(ts.Sheet(0.01, ts.IsotropicMaterial(70e9, 0.3)))
    with pytest.raises(ValueError, match="per cubic piece"):
        ts.Shell(surface=profile.surface, wall=wall)
    parts = {
        str(i): ts.Shell(surface=v, wall=wall, elements=4)
        for i, v in enumerate(profile.surface.pieces())
    }
    drawing = ts.Assembly(parts)
    assert drawing.area == pytest.approx(legacy.area["tube"], rel=1e-10)
    for i in (0, 1):
        u = np.linspace(0.001, 0.999, 35)
        actual = drawing.at(str(i), u=u)
        expected = profile((i + u) / 2)
        for quantity in ("x", "radius", "tangent", "curvature"):
            np.testing.assert_allclose(
                getattr(actual, quantity), getattr(expected, quantity), atol=2e-14
            )
    common = drawing.prepare(start=ts.Edge.clamped(), end=ts.Edge())
    applied = 1e3
    q = common.solve(ts.Case("pull", axial_force=applied, caps=True), geometry="linear")
    other = legacy.solve("pull")
    assert other.report["status"] == "computed"
    reaction = other.report["reactions"]["tube.start"][0]
    assert reaction == pytest.approx(-applied)
    assert q.reactions[0, 0] - applied == pytest.approx(reaction)
    end = legacy.nodes["tube", len(legacy.bounds["tube"]) - 1, 0]
    np.testing.assert_allclose(q.displacements[-1, :2], other.displacement[end, :2], rtol=3e-5)


def test_common_interstage_preserves_signed_pressure_and_eccentric_payload():
    from tensyl import study
    from tensyl.study.drawing import common

    spec = study.parse(study.example("interstage")).model_dump()
    spec["angles"] = 16
    for delta in (-5000, 5000):
        spec["cases"][str(delta)] = dict(
            geometry="linear", pressures={"aft": 150000, "forward": 150000 + delta}
        )
    m = Drawing.model_validate(spec).prepare()
    for name, pressure in (("test", 0), ("biased", 0), ("-5000", -5000), ("5000", 5000)):
        orders = (0, 1) if name == "biased" else None
        result = common.solve(m, name, orders=orders)
        expected = m.solve(name).report
        assert expected["status"] == "computed"
        assert result.pressure("common", u=0.4)["total"] == pressure
        reaction = 2 * np.pi * result.connection("skirt.start").reaction[0, 0]
        assert reaction == pytest.approx(expected["reactions"]["skirt.start"][0], abs=1e-6)
        for probe, part, u in (("skirtLip", "skirt", 1), ("lowerLip", "lower", 0)):
            actual = result.at(part, u=u, theta=0).displacement
            reference = np.array(expected["probes"][probe][0]["displacement"])
            assert np.linalg.norm(actual - reference) < 0.004 * np.linalg.norm(reference)
    for name in ("chill", "both"):
        with pytest.raises(ValueError, match="independent"):
            common.solve(m, name)


def test_common_spring_keeps_the_offset_and_reference_radius():
    from tensyl.study.drawing import common

    data = joint(n=16, elements=4).model_dump()
    data["parts"]["b"]["surface"]["radius"] = 0.97
    data["rings"]["rim"]["attachments"]["b.start"] = {
        "flex": dict(kind="elastic", stiffness=[1e9, 2e9, 3e9, 1e6]),
    }
    data["probes"] = {"tip": "b.end"}
    data["actions"]["pull"].update(
        measure="per_length", components=[1000 / (2 * np.pi * 0.97), 0, 0, 0]
    )
    m = Drawing.model_validate(data).prepare()
    result = common.solve(m, "pull")
    other = m.solve("pull").report
    assert result.model.layout.rings["rim"].radius == 1.0
    reaction = result.connection("a.start").reaction[0, 0] * 2 * np.pi
    assert reaction == pytest.approx(-1000)
    assert reaction == pytest.approx(other["reactions"]["a.start"][0])
    np.testing.assert_allclose(
        result.at("b", u=1, theta=0).displacement,
        other["probes"]["tip"][0]["displacement"],
        rtol=5e-4,
        atol=1e-15,
    )


def test_common_land_across_the_origin_checks_both_angular_discretizations():
    from tensyl.shells.system.compact import Fit
    from tensyl.study.drawing import common

    spec = joint(n=16, elements=4).model_dump()
    spec["walls"]["insert"] = dict(layers=[dict(kind="sheet", material="alloy", thickness=0.015)])
    spec["parts"]["a"]["bands"] = dict(strip=dict(wall="insert", count=3, span=0.20, angle=0.05))
    spec["probes"] = {"tip": "b.end"}
    model = Drawing.model_validate(spec).prepare()
    fit = Fit(stock=6, panel=6, sharp=False)
    result = common.solve(model, "pull", orders=range(0, 13, 3), enrichment=fit)
    assert result.at("a", u=0.5, theta=0).region == "strip"
    q = result.at("b", u=1, theta=0).displacement

    def tip(m):
        return np.asarray(m.solve("pull").report["probes"]["tip"][0]["displacement"])

    assert abs(tip(model)[1] / q[1] - 1) > 0.05
    spec["angles"] = 64
    np.testing.assert_allclose(q, tip(Drawing.model_validate(spec).prepare()), rtol=3e-4)
    spec["walls"]["insert"]["layers"][0]["thickness"] = [[0, 0.015], [1, 0.018]]
    with pytest.raises(ValueError, match="constant section"):
        common.solve(Drawing.model_validate(spec).prepare(), "pull")


def test_temperature_interpolation_keeps_the_two_ring_faces_separate():
    spec = joint().model_dump()
    spec.update(
        thermal_joints={
            "contact": dict(sides=["a.end", "b.start"], arcs={"whole": dict(conductance=0.2)})
        },
        temperatures={
            "flow": dict(
                conduct=True,
                boundaries={
                    "low": dict(part="a", start=0, end=0, value=100),
                    "high": dict(part="b", start=1, end=1, value=200),
                },
            )
        },
    )
    m = Drawing.model_validate(spec).prepare()
    f = m.temperature("flow")
    assert abs(f.heat.sum()) < 1e-10
    assert f.at("a", u=1) == pytest.approx(100 + 100 / 3)
    assert f.at("b", u=0) == pytest.approx(200 - 100 / 3)
    for name in ("a", "b"):
        ids = m.owners == name
        np.testing.assert_allclose(
            f.at(name, u=m.u[ids], theta=m.angle[ids]), f.values[ids], atol=1e-12, rtol=0
        )
    with pytest.raises(ValueError, match="finite angle"):
        f.at("a", u=-0.1)
    with pytest.raises(ValueError, match="Unknown"):
        f.at("other", u=0)


def test_temperature_interpolation_across_zero_uses_the_fitted_thermal_grid():
    spec = barrel(
        temperatures={
            "map": dict(
                conduct=True,
                boundaries={
                    "warm": dict(part="tube", start=0, end=0, span=1.1, angle=0.1, value=300),
                    "cold": dict(part="tube", start=1, end=1, value=200),
                },
            )
        },
    )
    m = spec.prepare()
    f = m.temperature("map")
    assert abs(f.heat.sum()) < 1e-9
    assert np.ptp(f.at("tube", u=0, theta=[0, np.pi])) > 1
    theta = np.array([-0.1, 0, 0.3])
    u = np.array([0, 0.4, 1])[:, None]
    np.testing.assert_allclose(
        f.at("tube", u=u, theta=theta),
        f.at("tube", u=u, theta=theta + 2 * np.pi),
        atol=1e-12,
        rtol=0,
    )
    np.testing.assert_allclose(f.at("tube", u=m.u, theta=m.angle), f.values, atol=1e-12, rtol=0)


@pytest.mark.parametrize("conduct", [False, True])
def test_uniform_temperature_enters_the_common_cylinder_with_the_natural_curvature(conduct):
    from tensyl.study.drawing import common

    boundaries = {"low": dict(part="tube", value=240)}
    if conduct:
        boundaries["low"].update(start=0, end=0)
        boundaries["high"] = dict(part="tube", start=1, end=1, value=240)
    data = barrel(
        angles=16,
        reference_temperature=290,
        probes={"tip": "tube.end"},
        temperatures={"cold": dict(conduct=conduct, boundaries=boundaries)},
        cases={"cool": dict(temperature="cold", geometry="linear")},
    ).model_dump()
    data["materials"]["alloy"]["properties"].update(
        E=[[240, 74e9], [290, 70e9]], alpha=[[240, 1.2e-5], [290, 2.2e-5]]
    )
    data["parts"]["tube"]["elements"] = 6
    m = Drawing.model_validate(data).prepare()
    state = common.solve(m, "cool")
    assert state.case.delta_temperature == pytest.approx(-50)
    sec = state.model.assembly.parts["tube"].wall
    assert sec.A[0, 0] == pytest.approx(74e9 * 0.01 / (1 - 0.3**2))
    alpha = -50 * 1.7e-5
    free = np.linalg.solve(sec.abd, sec.thermal * state.case.delta_temperature)
    np.testing.assert_allclose(
        free, [alpha + alpha**2 / 2] * 2 + [0, 0, alpha, 0], atol=1e-13, rtol=0
    )
    reference = m.solve("cool").report["probes"]["tip"][0]["displacement"]
    np.testing.assert_allclose(
        state.at("tube", u=1, theta=0).displacement, reference, rtol=5e-4, atol=1e-13
    )
    data["temperatures"]["cold"]["boundaries"]["low"]["value"] = (
        250 if conduct else [[0, 250], [1, 240]]
    )
    with pytest.raises(ValueError, match="uniform"):
        common.solve(Drawing.model_validate(data).prepare(), "cool")
