"""An unknown profile must never be skipped in an all-member envelope."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts
from tensyl import study

pytest.importorskip("numba")
pl = pytest.importorskip("polars")


def test_rank_every_gallery_wall_and_replay_one_in_material_coordinates():
    script = runpy.run_path(str(Path(__file__).parents[1] / "docs/examples/scripts/grid_trade.py"))
    rows, variants, cases, probes = script["compare"]()
    assert len(rows) == 30 and rows["converged"].all() and rows["rib"].null_count() == 0
    assert rows["rib.member"].max() >= 3
    for slug in ("kagome", "sandwich-star"):
        selected = rows.filter(pattern=slug, case="fill").row(0, named=True)
        saved = script["drawing"](selected["candidate"], variants, cases, probes, slug)
        replay = study.run(study.parse(saved.yaml()), jobs="service")
        job = replay.report["jobs"]["service"]
        location = ts.Probe(**job["peak_locations"]["rib"])
        sample = replay.objects["service"]
        assert location(sample) == pytest.approx(selected["rib"], rel=1e-10)
        state = sample.at("barrel", u=selected["rib.u"], side=selected["rib.side"])
        m = state.section.cell.members[selected["rib.member"]]
        fiber = (
            m.section.profile.z_min
            if selected["rib.fiber"] == "inward"
            else m.section.profile.z_max
        )
        c, s = np.cos(m.angle_rad), np.sin(m.angle_rad)
        e = state.strain_at(m.axial_eccentricity + fiber)
        assert 70e9 * (c * c * e[0] + s * s * e[1] + s * c * e[2]) == pytest.approx(
            selected["rib"], rel=1e-10
        )
        all_values = sample.strength().filter(part="barrel", quantity="axial_stress")
        assert all_values["value"].abs().max() == pytest.approx(abs(selected["rib"]), rel=1e-10)


def test_all_members_directional_limits_and_missing_profile():
    tank = study.prepare(study.parse(study.example("tank")))
    grid = tank.sections["grid"]
    cell = grid.cell
    assert cell is not None
    string, ring = cell.members
    incomplete = replace(
        cell, members=(string, replace(ring, section=replace(ring.section, profile=None)))
    )
    population = tank.base.designs({"barrel": ts.SectionSweep([ts.prepare(incomplete), grid])})
    peaks = {
        "compression": ts.Peak("barrel", "axial_stress", criterion="min"),
        "max": ts.Peak("barrel", "axial_stress", criterion="max", fiber="inward"),
    }
    case = tank.cases["fill"]
    table = population.solve(case, probes=peaks, size=2)
    assert table["compression.member"].dtype == pl.Int64
    assert "unavailable" in table["diagnostic"][0]
    assert table["compression.member"][0] is None and table["max"][0] is None
    wall = grid.wall
    assert isinstance(wall, ts.Orthogrid)
    sweep = tank.base.designs({"barrel": ts.OrthogridSweep(wall, total_height=[0.027, 0.029])})
    data = sweep.solve(case, probes=peaks, size=2)
    for i in (0, 1):
        solution = sweep.design(i).solve(case)
        for name, target in peaks.items():
            actual, station = target.find(solution)
            by_member = [replace(target, member=j)(solution) for j in (0, 1)]
            extreme = min if name == "compression" else max
            assert actual == pytest.approx(extreme(by_member), rel=1e-10)
            assert station(solution) == pytest.approx(data[name][i], rel=1e-10)
            assert station.member in (0, 1)
    assert data["compression"][0] == pytest.approx(table["compression"][1], rel=1e-10)
