"""Automatic angular checks use the complete drawing and no analyst probes."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")


def models(scale=1.0, contrast=1.0):
    mat = ts.IsotropicMaterial(70e9 / scale**2, 0.25, density=2700 / scale**3)
    wall = ts.prepare(ts.Skin(thickness=0.02 * scale, material=mat))
    band = ts.prepare(ts.Skin(thickness=0.02 * scale * contrast, material=mat))
    shell = ts.Shell(
        surface=ts.Cylinder(scale, 2 * scale),
        section=wall,
        elements=3,
        regions=(ts.Pattern(count=3, width=0.1 * scale).region("seam", band),),
    )
    edges = ts.Edge.clamped(), ts.Edge()
    chain = ts.Assembly({"b": shell}).prepare(start=edges[0], end=edges[1])
    stage = ts.Assembly({"b": shell}, rings={}).prepare(
        supports={"b.start": edges[0], "b.end": edges[1]}
    )
    return chain, stage


def test_equal_material_resolves_and_replays_on_both_topologies():
    chain, stage = models()
    control = ts.Accuracy(max_pairs=4)
    case = ts.Case(name="pull", axial_force=1000)
    a = chain.solve(case, accuracy=control, geometry="linear")
    opts = dict(loads=[ts.Action("b.end", axial=1000)], geometry="linear")
    b = stage.solve(accuracy=control, **opts)
    for s in (a, b):
        assert s.convergence.resolved
        assert s.convergence.status is ts.Status.RESOLVED_ON_MESH
        sample = s.convergence.history[-1]
        assert isinstance(sample, ts.Evidence)
        assert sample.residual == s.residual
        assert sample.orders == list(s.model.orders)
        assert s.convergence.orders == (0, 3, 6, 9, 12)
        assert s.convergence.table().height == 2
        assert s.convergence.history[-1]["work"] < 1e-15
        assert "b" in s.convergence.history[-1]["locations"]
    np.testing.assert_allclose(
        a._q, chain.fourier(orders=a.model.orders).solve(case, geometry="linear")._q, atol=1e-16
    )
    np.testing.assert_allclose(b.q, stage.fourier(b.model.orders).solve(**opts).q, atol=1e-16)


def test_force_guard_detects_a_footprint_even_at_equilibrium():
    a = ts.Action("b.end", pattern=ts.Pattern(span=0.1, angle=0.42), axial=3000)
    _, stage = models()
    state = stage.solve(loads=[a], accuracy=ts.Accuracy(max_pairs=2))
    checks = state.convergence
    assert checks.status == "order_limit"
    assert checks.orders == (0, 1, 2)
    assert state.residual < 1e-8
    assert checks.history[-1]["force"] > 0.1
    assert checks.history[-1]["worst_order"] > 2
    assert checks.history[-1]["work_order"] in (3, 4)
    assert state.model.assembly.parts["b"].elements == 3


def test_dimensionless_checks_and_zero_loading():
    rows = []
    for scale in (1.0, 1000.0):
        chain, _ = models(scale, 1.5)
        case = ts.Case(name="pull", axial_force=5000, caps=True)
        opts = ts.Accuracy(max_pairs=2)
        s = chain.solve(case, accuracy=opts, geometry="linear")
        assert not s.convergence.resolved
        rows.append([s.convergence.history[-1][k] for k in ("force", "motion", "work")])
    np.testing.assert_allclose(*rows, rtol=2e-7, atol=1e-11)
    assert chain.solve(ts.Case(name="zero"), accuracy=ts.Accuracy(max_pairs=4)).convergence.resolved
    with pytest.raises(ValueError, match="max_order"):
        ts.Accuracy(max_order=0)


def test_sweep_uses_zoned_mass_and_retains_unresolved_estimate():
    model, _ = models(contrast=2.0)
    sweep = model.designs(
        {"b": ts.SkinSweep(model.assembly.parts["b"].section.wall, thickness=[0.01, 0.02])}
    )
    case = ts.Case(name="service", axial_force=1000)
    options = ts.Accuracy(max_pairs=2)
    probe = ts.Probe("b", "N11", u=0.5, region="seam")
    rows = sweep.solve(case, accuracy=options, probes={"force_at_seam": probe})
    for row in rows.iter_rows(named=True):
        replay = sweep.design(row["candidate"])
        assert replay.assembly.mass == pytest.approx(row["mass"])
        assert not row["converged"] and row["diagnostic"] == "order_limit"
        state = replay.solve(case, accuracy=options)
        with pytest.raises(ValueError, match="Resolve the equilibrium"):
            state.linearize({"force": probe})
        assert probe(state) == pytest.approx(row["force_at_seam"], rel=1e-9)
        assert row["equilibrium_orders"] == list(state.model.orders)


def test_yaml_defaults_and_limit_survive_study_roundtrip(tmp_path):
    import json

    from tensyl import study
    from tensyl.study.cli import _summary

    chain, stage = models(contrast=2.0)
    for model in (chain, stage):
        named = model is stage
        case = ts.Case(name="service", axial_force=0 if named else 1e3)
        loads = {"service": [ts.Action("b.end", axial=1e3)]} if named else {}
        job = dict(
            kind="service" if named else "solve",
            case=case.name,
            accuracy={"max_pairs": 2},
            absolute={"rim": 1.0e-8},
        )
        source = study.capture(
            model,
            id="auto",
            units="SI",
            cases=[case],
            loads=loads,
            jobs={"auto": job},
            probes={"rim": ts.Probe("b", "axial", u=1.0)},
        )
        run = study.run(study.parse(source.yaml()))
        result = json.loads(run.json())
        row = result["jobs"]["auto"]
        assert result["status"] == row["status"] == "partial"
        assert row["convergence"]["status"] == "order_limit"
        (reading,) = row["convergence"]["history"][0]["outputs"]
        assert reading["tolerance"] == pytest.approx(1.0e-8 + 0.005 * abs(reading["estimate"]))
        assert reading["status"] == "equilibrium"
        assert reading["quality"] == "estimate"
        first = row["convergence"]["history"][0]
        limits = row["convergence"]["limits"]
        balanced = first["balance"] <= limits["force"] and first["work"] <= limits["work"]
        why = "unchecked" if balanced else "equilibrium"
        assert reading["reason"] == why and reading["action"]
        assert "_previous" not in row["convergence"]
        assert f"rim    estimate    {why}" in _summary(result)
        html = run.write_html(tmp_path / "auto.html").read_text()
        serialized = json.loads(html.split('id="data">', 1)[1].split("</script>", 1)[0])
        assert serialized["report"]["jobs"]["auto"]["convergence"] == row["convergence"]
        assert row["equilibrium_orders"] == [0, 3, 6]
        assert row["convergence"]["history"][0]["checked"] == [0, 3, 6, 9, 12]


def test_selected_levels_keep_the_physical_arc_and_angular_budget():
    chain, stage = models(contrast=1.5)
    case = ts.Case(name="pull")
    pattern = ts.Pattern(span=0.55)
    ring = ts.RingLoad(at="end", pattern=pattern, cosine=(1200, 0, 0))
    probe = ts.Probe("b", "N11", u=0.5, region="seam")
    for model, action in [(chain, ring), (stage, ts.Action("b.end", axial=1200, pattern=pattern))]:
        sweep = model.designs(
            {"b": ts.SkinSweep(model.assembly.parts["b"].section.wall, thickness=[0.02])}
        )
        control = ts.Accuracy(max_pairs=2)
        loads = {case.name: [action]}
        rows = sweep.refinement(
            case,
            candidates=[0],
            factors=[1, 2],
            loads=loads,
            probes={"seam": probe},
            accuracy=control,
            orders=range(3),
        )
        assert rows["equilibrium_orders"].to_list() == [[0, 1, 2]] * 2
        assert not any(rows["converged"])
        assert rows["seam.change"].null_count() == 2
        assert rows["elements"].to_list() == [3, 6]
        assert rows["orders_positive"].to_list() == [True, True], rows["diagnostic"]
        for factor, value in zip([1, 2], rows["seam"], strict=True):
            mesh = model if factor == 1 else model.refine(factor)
            point = mesh.fourier(
                orders=range(3), enrichment=control.enrichment, loads=[action]
            ).solve(case, loads=[action])
            assert value == pytest.approx(probe(point), rel=1e-7)
    sequence = chain.solve_many(
        [case, ts.Case(name="next")], loads={case.name: [ring]}, accuracy=control, warm_start=True
    )
    assert sequence["pull"].model.orders == (0, 1, 2)
    assert sequence["next"].model.orders == (0, 3, 6)


def test_clustered_low_load_tangent_matches_the_full_matrix():
    from tensyl.shells.analysis.matrix_free import CoupledTangent

    chain, _ = models(contrast=1.5)
    action = ts.RingLoad(at="end", pattern=ts.Pattern(span=0.55), cosine=(1200, 0, 0))
    fixed = chain.refine(2).fourier(orders=range(3))
    state = fixed.solve(ts.Case(name="pull"), loads=[action])
    tangent = CoupledTangent(state, range(3))
    tangent.prepare()
    matrix = tangent @ np.eye(tangent.shape[0])
    value = np.linalg.eigvalsh(matrix)[0]
    checked = state.stability(orders=range(3))
    assert checked.ratio == pytest.approx(value, rel=2e-7)
    assert checked.residual < 1e-6


@pytest.mark.parametrize("stage", [False, True])
def test_motion_receipt_matches_part_norm_and_tracks_physical_station(stage):
    model = models(contrast=1.5)[stage]
    options = (
        dict(loads=[ts.Action("b.end", axial=1e4)])
        if stage
        else dict(case=ts.Case(name="pull", axial_force=1e4))
    )
    state = model.solve(accuracy=ts.Accuracy(max_pairs=4), geometry="linear", **options)
    first, last = state.convergence.history
    assert first["observed"] is None
    assert first["predicted"]["ratio"] == pytest.approx(first["motion"])
    estimates = (last["predicted"], last["observed"])
    assert last["motion"] == pytest.approx(max(x["scaled"] / x["reference"] for x in estimates))
    for x in estimates:
        assert x["part"] == "b" and 0 <= x["u"] <= 1 and x["component"]
        assert x["scale"] > 0
    assert set(first["orders"]) < set(last["orders"]) < set(last["checked"])


def test_failed_wider_basis_preserves_one_successful_sample(monkeypatch):
    chain, _ = models()
    solve = ts.Model.solve

    def fail_enlargement(model, *args, **kwargs):
        if model.orders[-1] > 6:
            raise ts.ConvergenceError("wider solve failed")
        return solve(model, *args, **kwargs)

    monkeypatch.setattr(ts.Model, "solve", fail_enlargement)
    result = chain.solve(ts.Case("pull", axial_force=1000), accuracy=ts.Accuracy(max_pairs=4))
    assert result.model.orders == (0, 3, 6)
    assert result.convergence.status is ts.Status.SOLVER_LIMIT
    assert result.convergence.diagnostic == "wider solve failed"
    assert len(result.convergence.history) == 1
