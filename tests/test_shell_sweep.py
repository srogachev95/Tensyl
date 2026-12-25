"""Physical design identity, batching and scalar replays for a common meridian."""

import os
import runpy
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

numba = pytest.importorskip("numba")
pl = pytest.importorskip("polars")
EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples" / "scripts"
GRID = runpy.run_path(str(EXAMPLES / "prepared_wall.py"))["wall"]
SKIN = ts.Skin(thickness=0.003, material=GRID.material)


def tank(n=8):
    face = ts.prepare(SKIN)
    return ts.Assembly(
        {
            "aft": ts.Shell(
                surface=ts.EllipsoidalHead(radius=1.5, depth=0.75, end="start"),
                section=face,
                elements=n,
            ),
            "barrel": ts.Shell(
                surface=ts.Cylinder(1.5, 4.0), section=ts.prepare(GRID), elements=2 * n
            ),
            "forward": ts.Shell(
                surface=ts.EllipsoidalHead(radius=1.5, depth=0.75, end="end"),
                section=face,
                elements=n,
            ),
        }
    ).prepare()


def study():
    model = tank()
    gauges = np.array([0.002, 0.003, 0.004])
    heads = ts.SkinSweep(SKIN, thickness=gauges[:, None])
    gauges[:] = 0  # The sweep owns its axes.
    barrels = ts.OrthogridSweep(GRID, skin_thickness=[0.001, 0.002, 0.003, 0.0])
    return model.designs({"aft": heads, "forward": heads, "barrel": barrels})


def test_mass_index_and_catalog_and_unknowns():
    population = study()
    assert population.shape == (3, 4) and len(population) == 12
    table = population.candidates()
    assert isinstance(table, pl.DataFrame)
    assert table["candidate"].to_list() == list(range(12))
    assert table["mass"].null_count() == 3
    assert table["diagnostic"][3] == "barrel.skin_thickness_nonpositive"
    assert population.candidates(start=4, stop=8).equals(table.slice(4, 4))
    for record in table.filter("valid").iter_rows(named=True):
        i = record["candidate"]
        assembly = population.design(i).assembly
        assert assembly.mass == pytest.approx(record["mass"])
        assert record["aft.thickness"] == record["forward.thickness"] == 0.002 + 0.001 * (i // 4)
        assert record["barrel.skin_thickness"] == 0.001 * (1 + i % 4)
    with pytest.raises(IndexError):
        population.design(12)
    with pytest.raises(ValueError, match="skin_thickness"):
        population.design(3)
    model = tank()
    missing = ts.prepare(replace(SKIN, material=replace(SKIN.material, density=None)))
    catalog = ts.SectionSweep([missing, ts.prepare(GRID)])
    other = model.designs({"barrel": catalog})
    assert other.candidates()["mass"].null_count() == 1
    assert other.design(0).assembly.mass is None
    assert other.design(1).assembly.mass == pytest.approx(model.assembly.mass)


def test_all_patterns_and_thermal_inputs_agree_with_independent_preparations():
    gallery = runpy.run_path(str(EXAMPLES / "pattern_gallery.py"))
    sections = [ts.prepare(p.cell) for p in gallery["build_patterns"]()]
    model = tank()
    catalog = model.designs({"barrel": ts.SectionSweep(sections)})
    for population in [catalog, study()]:
        data = population._batch(np.arange(len(population)))
        for i in np.nonzero(data.error == "")[0]:
            parts = population.design(int(i)).assembly.parts
            for name, group in data.parts.items():
                section = parts[name].section
                np.testing.assert_allclose(group.abd[i], section.abd, rtol=1e-13, atol=1e-8)
                assert group.expansion[i] == (section.thermal is not None)
                if section.thermal is not None:
                    np.testing.assert_allclose(
                        group.thermal[i],
                        section.thermal.equivalent_load(1)[:6],
                        rtol=1e-13,
                        atol=1e-10,
                    )


def test_empty_invalid_and_mismatched_populations():
    m = tank()
    with pytest.raises(ValueError, match="broadcast"):
        m.designs(
            {
                "barrel": ts.SkinSweep(SKIN, thickness=[0.003, 0.005]),
                "aft": ts.SkinSweep(SKIN, thickness=[0.003, 0.004, 0.005]),
            }
        )
    with pytest.raises(KeyError, match="part"):
        m.designs({"typo": ts.SectionSweep([ts.prepare(SKIN)])})
    with pytest.raises(ValueError, match="empty"):
        m.designs({"barrel": ts.SkinSweep(SKIN, thickness=[])})
    with pytest.raises(TypeError, match="catalog"):
        ts.SectionSweep([GRID])
    population = m.designs({"barrel": ts.SkinSweep(SKIN, thickness=[np.inf, 0.005])})
    with np.errstate(invalid="raise"):
        table = population.solve(ts.Case(name="proof", pressure=40_000))
    assert table["converged"].to_list() == [False, True]
    assert table["diagnostic"][0].startswith("barrel.")
    assert (
        not m.designs({"barrel": ts.SkinSweep(SKIN, thickness=[np.nan, -1.0, 0.0])})
        .candidates()["valid"]
        .any()
    )


def test_stream_nonlinear_cases_and_replay_physical_probes():
    population = study()
    cases = [
        ts.Case(name="pressure", pressure=40000),
        ts.Case(name="thermal", delta_temperature=-30),
    ]
    probes = {
        "joint": ts.Probe("barrel", "N11", u=0.0),
        "tip": ts.Probe("barrel", "axial_stress", u=0.1, member="ring", fiber="outward"),
        "root": ts.Probe("barrel", "axial_stress", u=0.1, member="stringer", fiber="inward"),
        "head": ts.Probe("aft", "von_mises", u=0.8, fiber="inward"),
        "pole": ts.Probe("forward", "strain22", u=1.0),
        "movement": ts.Probe("barrel", "radial", u=0.5),
        "change": ts.Probe("barrel", "curvature11", u=0.5, side="left"),
    }
    chunks = list(population.chunks(cases, size=7, probes=probes))
    assert list(map(len, chunks)) == [7, 7, 7, 3]
    table = pl.concat(chunks)
    assert table["candidate"].to_list() == np.repeat(np.arange(12), 2).tolist()
    assert table["case"].to_list() == ["pressure", "thermal"] * 12
    assert table["converged"].sum() == 18
    assert table["positive_definite"].null_count() == 6
    assert table["movement"].null_count() == 6
    # A different final chunk can place a matrix product on another SIMD lane.
    repeated = population.solve(cases, size=7, probes=probes, start=2, stop=6)
    expected = table.slice(4, 8)
    assert repeated.schema == expected.schema
    for name, dtype in table.schema.items():
        a, b = repeated[name], expected[name]
        if dtype.is_float():
            assert a.is_null().equals(b.is_null())
            np.testing.assert_allclose(a.to_numpy(), b.to_numpy(), rtol=1e-12, atol=1e-12)
        else:
            assert a.equals(b)
    for i in (0, 5, 10):
        model = population.design(i)
        for j, case in enumerate(cases):
            row = table.row(2 * i + j, named=True)
            direct = model.solve(case)
            assert row["iterations"] == direct.iterations
            assert row["positive_definite"] == direct.positive_definite
            assert row["mass"] == pytest.approx(model.assembly.mass)
            for key, probe in probes.items():
                # Different assembly ordering only affects roundoff. Stresses
                # close to zero after thermal subtraction need an absolute tolerance.
                atol = 5e-6 if key in ("tip", "root", "head") else 1e-10
                assert row[key] == pytest.approx(probe(direct), rel=5e-10, abs=atol)
    bad = table.row(7, named=True)
    assert bad["diagnostic"] == "barrel.skin_thickness_nonpositive" and bad["iterations"] == 0
    assert all(bad[key] is None for key in probes)


def test_cell_catalog_preserves_missing_recovery_and_thermal_capabilities():
    table = ts.SectionSweep(
        [
            ts.prepare(GRID),
            ts.prepare(SKIN),
            ts.prepare(ts.ABDStiffness.from_tangent(ts.isotropic_plate(SKIN.material, 0.003).C8)),
        ]
    )
    sweep = tank().designs({"barrel": table})
    direction = ts.Probe("barrel", "axial_stress", u=0.5, member="ring", fiber="inward")
    ref = ts.Probe("barrel", "sigma11", u=0.5, fiber="inward")
    cases = [ts.Case(name="proof", pressure=50000), ts.Case(name="cold", delta_temperature=-10.0)]
    data = sweep.solve(cases, probes={"rib": direction, "skin": ref}, size=7)
    assert data["valid"].all()
    assert data["converged"].to_list() == [True] * 5 + [False]
    assert data["diagnostic"][5] == "barrel.missing_expansion"
    assert data["diagnostic"][2] == "rib.unavailable"
    assert data["diagnostic"][4] == "rib.unavailable skin.unavailable"
    assert data["rib"][0] == pytest.approx(direction(sweep.design(0).solve(cases[0])))
    assert data["skin"][3] == pytest.approx(ref(sweep.design(1).solve(cases[1])), abs=1e-6)
    assert data["mass"].null_count() == 2
    bare = tank().designs({"barrel": ts.SkinSweep(SKIN, thickness=[0.002, 0.003])})
    missing = bare.solve(cases[0], size=7, probes={"rib": direction, "skin": ref})
    assert missing["converged"].all() and missing["rib"].null_count() == 2
    assert missing["diagnostic"].to_list() == ["rib.unavailable"] * 2


def test_failure_is_per_row_and_never_reports_an_unequilibrated_value():
    pop = study()
    cases = [ts.Case(name="zero"), ts.Case(name="pressure", pressure=20000)]
    data = pop.solve(
        cases, probes={"value": ts.Probe("aft", "radial", u=0.5)}, max_iterations=1, size=7
    )
    for row in data.iter_rows(named=True):
        if not row["valid"]:
            assert row["iterations"] == 0 and row["value"] is None
        elif row["case"] == "zero":
            assert row["value"] == 0 and row["converged"]
        else:
            assert not row["converged"] and row["positive_definite"] is None
            assert row["value"] is None and row["diagnostic"] == "iteration_limit_step_1"
    with pytest.raises(ValueError, match="collide"):
        pop.solve(cases, probes={"mass": ts.Probe("aft", "M22", u=0.5)})
    with pytest.raises(ValueError, match="unique"):
        pop.solve(cases * 2)
    with pytest.raises(ValueError, match="tolerance"):
        pop.solve(cases, tolerance=1.0)


@pytest.mark.parametrize("held", [True, False])
def test_steps_and_frozen_component_and_axial_end_control(held):
    surface = ts.Cylinder(2.0, 4.0)
    part = ts.Shell(surface=surface, section=ts.prepare(GRID), elements=16)
    model = ts.Assembly({"wall": part, "fixed": replace(part, section=ts.prepare(SKIN))}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge(axial=held)
    )
    load = ts.Case(
        name="push", extension=-0.003 if held else 0.0, axial_force=0.0 if held else -500000.0
    )
    sweep = model.designs(
        {"wall": ts.OrthogridSweep(replace(GRID, side="outward"), ring_pitch=[0.2, 0.3, 0.4])}
    )
    probes = {
        "axial": ts.Probe("fixed", "axial", u=1.0),
        "stress": ts.Probe("fixed", "sigma11", u=0.6, fiber="outward"),
        "rib": ts.Probe("wall", "axial_stress", u=0.5, fiber="centroid", member=0),
    }
    results = sweep.solve(load, probes=probes, steps=3, size=7)
    for i, row in enumerate(results.iter_rows(named=True)):
        check = sweep.design(i).solve(load, steps=3)
        assert row["mass"] == pytest.approx(check.model.assembly.mass)
        assert row["iterations"] == check.iterations
        assert row["converged"]
        for name, probe in probes.items():
            assert row[name] == pytest.approx(probe(check), rel=1e-10, abs=1e-12)


def test_compiled_assembly_matches_band():
    from tensyl.shells.solve import sweep

    b = tank(n=4)._band
    rng = np.random.default_rng(29)
    k = rng.normal(size=(len(b.indices), 12, 12))
    k = k + k.swapaxes(-2, -1)
    band = np.zeros((b.size, b.width))
    force = np.ones(b.size)
    for indices, block in zip(b.indices, k, strict=True):
        sweep._scatter(band, indices, block)
    sweep._pin(band, force, b.fixed)
    np.testing.assert_array_equal(band.T, b.assemble(k))
    np.testing.assert_array_equal(force[b.fixed], 0.0)


@pytest.mark.parametrize("invalid", [np.nan, np.inf])
def test_one_bad_design_leaves_neighbors_alone(monkeypatch, invalid):
    from tensyl.shells.solve import sweep

    model = tank()
    case = ts.Case(name="cold", pressure=40_000, delta_temperature=-30)
    sections = [ts.prepare(replace(SKIN, thickness=t)) for t in np.linspace(0.002, 0.004, 16)]
    clean = model.designs({"barrel": ts.SectionSweep(sections)}).solve(case, orders=range(8))
    sections[7] = ts.prepare(replace(SKIN, material=replace(SKIN.material, alpha=None)))
    population = model.designs({"barrel": ts.SectionSweep(sections)})
    prepare = sweep.inputs

    def contaminate(model, batch, cases):
        data = prepare(model, batch, cases)
        assert data.abd.shape == (16, 3, 6, 6)
        data.abd[3, 1, 0, 0] = invalid
        return data

    monkeypatch.setattr(sweep, "inputs", contaminate)
    with np.errstate(invalid="raise"):
        table = population.solve(case, orders=range(8))
    assert table["diagnostic"][3] == "nonfinite_tangent"
    assert table["diagnostic"][7] == "barrel.missing_expansion"
    assert table["converged"].sum() == 14
    assert table["checked_orders"].null_count() == 2
    neighbors = ~pl.col("candidate").is_in([3, 7])
    assert table.filter(neighbors).equals(clean.filter(neighbors))


def test_iteration_limit_is_reported():
    population = tank().designs({"barrel": ts.SkinSweep(SKIN, thickness=[0.002, 0.003, 0.004])})
    table = population.solve(ts.Case(name="proof", pressure=40_000), max_iterations=1)
    assert table["diagnostic"].to_list() == ["iteration_limit_step_1"] * 3
    assert not table["converged"].any()


def test_zero_load_scale_and_pivoted_corrections_are_local_to_one_pair():
    from tensyl.shells.solve import sweep

    model = tank()
    population = model.designs({"barrel": ts.SkinSweep(SKIN, thickness=np.full(4, 0.003))})
    data = sweep.inputs(model, population._batch(np.arange(4)), [ts.Case(name="zero")] * 4)
    # A pure moment has no membrane load, so use its initial imbalance.
    # The two artificial stiffnesses exercise singular and invertible pivots.
    data.abd[0] = 0.0
    data.thermal[1, :, 3] = 10.0
    data.abd[2] *= -1.0
    state = sweep.run(model, data, (0,), steps=2, max_iterations=24, tolerance=1e-8)
    assert state.error.tolist() == ["singular_tangent", "", "", ""]
    assert state.iterations[1] > 2 and np.max(abs(state.q[1])) > 0.0
    assert state.positive.tolist() == [False, True, False, True]
    assert state.failed[:, 0].tolist() == [False, False, True, False]


def test_twisted_laminate_uses_the_complex_orders():
    from tensyl.shells.system.fourier import FourierTangent, real_coefficients

    ply = ts.OrthotropicPlyMaterial(130e9, 9e9, 4e9, 0.25, 5e9, 4e9)
    layers = [ts.Ply(ply, 0.002, np.deg2rad(a)) for a in (45, 45, 0)]
    section = ts.prepare(ts.laminate_plate(layers))
    assert section.abd[3, 5] != 0
    part = ts.Shell(surface=ts.Cylinder(1.2, 1.0), section=section, elements=8)
    model = ts.Assembly({"left": part, "right": part}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge()
    )
    population = model.designs({"left": ts.SectionSweep([section])})
    case = ts.Case(name="vacuum", pressure=-20_000, caps=True)
    state = population.design(0).solve(case)
    coefficients = FourierTangent(state).coefficients
    assert len(coefficients) == 7
    assert real_coefficients(coefficients, model._mesh.azimuthal) is None
    check = state.stability(orders=range(13))
    assert check.nonpositive
    table = population.solve(case, orders=range(13))
    assert table["nonpositive_orders"].to_list() == [list(check.nonpositive)]


def test_twist_at_both_joints_preserves_the_full_pullback():
    from tensyl.shells.solve import sweep

    # Both ends of the middle element share their rotation with a neighbor.
    part = ts.Shell(surface=ts.Cylinder(1.2, 1.0), section=ts.prepare(SKIN), elements=1)
    model = ts.Assembly({"a": part, "b": part, "c": part}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge()
    )
    joints = model._mesh.joints
    assert joints is not None
    rng = np.random.default_rng(83)
    raw = rng.normal(scale=0.03, size=(3, 12))
    force = rng.normal(size=(3, 12))
    blocks = rng.normal(size=(3, 5, 12, 12))
    blocks[:, ::2] += blocks[:, ::2].swapaxes(-2, -1)
    blocks[:, 1::2] -= blocks[:, 1::2].swapaxes(-2, -1)
    mapped = joints.axis(raw)
    expected_force, expected_tangent = mapped.pull(force, blocks[:, 0])
    expected = mapped.polynomial(blocks, force)
    assert expected.shape[1] == 7
    work = sweep._workspace()
    for i, e in enumerate(joints.elements):
        work.raw[:] = work.local[:] = raw[e]
        work.force[:] = force[e]
        work.tangent[:] = blocks[e]
        D, A = joints.D[i], joints.A[i]
        slip = sweep._joint(work, D, A)
        assert slip
        np.testing.assert_allclose(work.local, mapped.local[e], rtol=1e-14, atol=1e-16)
        assert sweep._pull(work, D, A, True, slip) == 7
        np.testing.assert_allclose(work.pulled, expected[e], rtol=1e-14, atol=1e-15)
        assert sweep._pull(work, D, A, False, slip) == 1
        np.testing.assert_allclose(work.force, expected_force[e], rtol=1e-14, atol=1e-15)
        np.testing.assert_allclose(work.pulled[0], expected_tangent[e], rtol=1e-14, atol=1e-15)


def test_poles_need_orders_one_and_two():
    population = tank(n=24).designs({"barrel": ts.SkinSweep(SKIN, thickness=[0.002, 0.005])})
    case = ts.Case(name="vacuum", pressure=-40_000)
    orders = (1, 2, 3)
    table = population.solve(case, orders=orders)
    for i, row in enumerate(table.iter_rows(named=True)):
        check = population.design(i).solve(case).stability(orders=orders)
        assert row["nonpositive_orders"] == list(check.nonpositive)
        assert row["orders_positive"] == check.positive_definite


@pytest.mark.parametrize("threads", [1, 4])
def test_results_do_not_depend_on_threads_or_size(threads):
    # Numba fixes the pool size at import. Start with room for both thread counts
    # even when the parent process runs with NUMBA_NUM_THREADS=1.
    script = """
import sys
import numba
from assembly import cases, population, probes

designs = population(8, 35)
def solve(size):
    return designs.solve(cases, probes=probes, size=size, orders=range(8))

numba.set_num_threads(1)
expected = solve(1)
numba.set_num_threads(int(sys.argv[1]))
for size in (1, 7, 64):
    table = solve(size)
    assert table.equals(expected)
    for name, dtype in table.schema.items():
        if dtype.is_float():
            assert table[name].to_numpy().tobytes() == expected[name].to_numpy().tobytes()
"""
    subprocess.run(
        [sys.executable, "-c", script, str(threads)],
        cwd=EXAMPLES.parents[2] / "benchmarks",
        env=dict(os.environ, NUMBA_NUM_THREADS="4"),
        check=True,
        timeout=180,
    )


@pytest.mark.parametrize("size", [1, 2])
def test_order_one_rejects_free_tilt_before_yielding_any_case(size):
    shell = ts.Shell(surface=ts.Cylinder(1.2, 2.0), section=ts.prepare(SKIN), elements=8)
    model = ts.Assembly({"tube": shell}).prepare(start=ts.Edge(), end=ts.Edge())
    population = model.designs({"tube": ts.SkinSweep(SKIN, thickness=[0.003])})
    cases = [ts.Case(name="zero"), ts.Case(name="axial", axial_force=1)]
    chunks = population.chunks(cases, orders=[1], size=size)
    with pytest.raises(ValueError, match="tilt restraint"):
        next(chunks)


@pytest.mark.skipif(sys.platform not in ("darwin", "linux"), reason="ru_maxrss units")
def test_memory_does_not_grow_with_size():
    # Warm the cache first. Both interpreters then solve the same 256 pairs.
    study = runpy.run_path(str(EXAMPLES.parents[2] / "benchmarks" / "assembly.py"))
    study["population"](40, 1).solve(study["cases"], orders=range(81))
    script = """
from assembly import cases, population, probes
import resource, sys

result = population(40, 128).solve(cases, orders=range(81), probes=probes, size=int(sys.argv[1]))
assert result["converged"].all() and not result["orders_positive"].null_count()
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(rss if sys.platform == 'darwin' else rss * 1024)
"""

    def peak(size):
        return int(
            subprocess.check_output(
                [sys.executable, "-c", script, str(size)],
                cwd=EXAMPLES.parents[2] / "benchmarks",
                env=dict(os.environ, NUMBA_NUM_THREADS="4"),
                timeout=180,
            )
        )

    small = peak(32)
    large = peak(256)
    assert large - small < 60_000_000


def test_population_fourier_screen_preserves_order_coverage_and_nonpositive_tangents():
    part = ts.Shell(surface=ts.Cylinder(2.0, 4.0), section=ts.prepare(GRID), elements=32)
    m = ts.Assembly({"tank": part}).prepare(
        start=ts.Edge(axial=True, radial=True, circumferential=True),
        end=ts.Edge(radial=True, circumferential=True),
    )
    population = m.designs({"tank": ts.OrthogridSweep(GRID, skin_thickness=[0.002, 0.004, 0.0])})
    cases = [
        ts.Case(name="vacuum", pressure=-48000, caps=True),
        ts.Case(name="fill", pressure=50000, caps=True),
    ]
    orders = range(31)
    table = population.solve(cases, size=7, orders=orders)
    assert table["orders_positive"][0] is False
    assert table["positive_definite"][0] is True
    assert table["orders_positive"][1] is True
    assert table["orders_positive"][4] is None
    for row in table.iter_rows(named=True):
        if not row["converged"]:
            assert row["nonpositive_orders"] is None and row["checked_orders"] is None
        else:
            case = next(case for case in cases if case.name == row["case"])
            check = population.design(row["candidate"]).solve(case).stability(orders=orders)
            assert row["checked_orders"] == list(orders)
            assert row["nonpositive_orders"] == list(check.nonpositive)
            assert row["orders_positive"] == check.positive_definite
    with pytest.raises(ValueError, match="unique"):
        population.solve(cases, orders=[0, 2, 2])


def test_refinement_keeps_false_negative_and_compares_like_for_like():
    # The coarse mesh looks equilibrated, yet entirely misses the instability.
    build = runpy.run_path(str(EXAMPLES.parents[2] / "benchmarks" / "assembly.py"))["population"]
    trade = build(12, 6)
    case = ts.Case(name="vacuum", pressure=-40000.0)
    probe = ts.Probe("aft", "radial", u=0.25)
    data = trade.refinement(case, candidates=[5, 0], orders=range(10), size=2, probes={"x": probe})
    assert data["candidate"].to_list() == [5, 0, 5, 0, 5, 0]
    assert data["elements"].to_list() == [48, 48, 96, 96, 192, 192]
    assert data["converged"].all()
    assert data["sign_changed"].to_list() == [None, None, False, True, False, False]
    assert data["orders_changed"].to_list() == [None, None, False, True, False, True]
    assert data["nonpositive_orders"].to_list() == [[], [], [], [0, 1, 2], [], [0, 1, 2, 3]]
    assert data["x.change"][3] == pytest.approx(data["x"][3] - data["x"][1], abs=1e-16)
    assert data["x.change"][0] is None
    with pytest.raises(ValueError, match="unique candidate"):
        trade.solve(case, candidates=[1, 1])
    with pytest.raises(ValueError, match="either candidate"):
        trade.solve(case, candidates=[1], stop=2)
    with pytest.raises(ValueError, match="increasing"):
        trade.refinement(case, candidates=[1], factors=(1, 3, 2))


def test_moving_peaks_cover_both_faces_limits_and_failed_cases():
    pop = study()
    load = ts.Case(name="operating", pressure=5e4, delta_temperature=-30.0)
    peaks = {
        "tip": ts.Peak("barrel", "axial_stress", member="stringer"),
        "ring": ts.Peak("barrel", "axial_stress", member="ring", fiber="inward", criterion="min"),
        "shell": ts.Peak("barrel", "von_mises"),
        "head": ts.Peak("aft", "von_mises", samples_per_element=7),
        "back": ts.Peak("forward", "sigma11", criterion="min"),
        "force": ts.Peak("barrel", "N22", criterion="max"),
        "shape": ts.Peak("barrel", "radial"),
        "strain": ts.Peak("aft", "strain22"),
    }
    data = pop.solve(load, probes=peaks, size=4)
    assert data["tip.side"].dtype == pl.String and data["tip.fiber"].dtype == pl.String
    assert "shape.fiber" not in data.columns and data["tip.u"].null_count() == 3
    # Distinguish genuine migration from the mirrored location on a
    # fore-aft symmetric barrel.
    u = data["shell.u"].drop_nulls().to_numpy()
    assert np.ptp(np.minimum(u, 1 - u)) > 1.0e-3
    for row in data.filter("valid").iter_rows(named=True):
        state = pop.design(row["candidate"]).solve(load)
        for key, peak in peaks.items():
            value = row[key]
            assert value == pytest.approx(peak(state), rel=1.0e-9, abs=1.0e-11)
            fixed = ts.Probe(
                peak.part,
                peak.quantity,
                u=row[key + ".u"],
                side=row[key + ".side"],
                member=peak.member,
                fiber=row.get(key + ".fiber"),
            )
            # Re-locating a sample inside a short element incurs roundoff.
            assert fixed(state) == pytest.approx(value, rel=2.0e-9, abs=1.0e-11)
    result = pop.refinement(load, candidates=[4], probes={"tip": peaks["tip"]}, factors=(1, 2))
    assert result["tip.change"][1] == pytest.approx(result["tip"][1] - result["tip"][0])
    with pytest.raises(ValueError, match="collide"):
        pop.solve(load, probes={"head": peaks["head"], "head.u": peaks["strain"]})
    with pytest.raises(ValueError, match="axisymmetric"):
        pop.solve(load, probes={"edge": ts.Peak("barrel", "radial", region="land")})


@pytest.mark.parametrize("chunk", [1, 2, 4])
def test_peak_catalog_keeps_the_missing_features_null_and_all_ids(chunk):
    pop = tank().designs({"barrel": ts.SectionSweep([ts.prepare(SKIN), ts.prepare(GRID)])})
    rib = ts.Peak("barrel", "axial_stress", member="stringer")
    out = pop.solve(ts.Case(name="tension", pressure=5e4), probes={"rib": rib}, size=chunk)
    assert out["diagnostic"].to_list() == ["rib.unavailable", ""]
    for col in ("rib", "rib.u", "rib.side", "rib.fiber"):
        assert out[col][0] is None and out[col][1] is not None
    with pytest.raises(ValueError, match="criterion|magnitude"):
        ts.Peak("wall", "M11", criterion="none")  # ty: ignore[invalid-argument-type]
