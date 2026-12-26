"""Trace the study through the same shell as the direct engineering workflow."""

from __future__ import annotations

import json

import numpy as np
import pytest

from tensyl import study


def test_replay_section_input_without_solver():
    spec = study.parse(study.example("section"))
    bound = study.prepare(spec)
    run = study.run(bound)
    report = json.loads(run.json())
    assert report == run.report
    assert report["format"] == "tensyl.result/v1"
    assert report["status"] == "computed" and report["jobs"] == {}
    section = report["sections"]["inward"]
    assert section["abd"][0][3] < 0 and section["areal_mass"] > 5.4
    assert "skin_stress" in section["capabilities"]
    replay = study.validate(study.parse(report["input"]))
    assert replay["input_sha256"] == report["input_sha256"]
    assert replay["status"] == "validated"
    with pytest.raises(ValueError, match="job names"):
        study.run(bound, jobs="missing")


def test_section_response_buckling_and_replayable_rows():
    pytest.importorskip("numba")
    data = study.parse(study.example()).model_dump()
    data["jobs"]["vacuum"]["mode_shapes"] = True
    run = study.run(study.parse(data))
    report = json.loads(run.json())
    assert report["status"] == "computed"
    assert report["assembly"]["axisymmetric_free_dofs"] == 962
    other = study.validate(study.parse(study.example("patterned")))["assembly"]
    assert len(other["source_sha256"]) == 64
    for key in ("revision", "source_sha256"):
        assert other[key] == report["assembly"][key]
    jobs = report["jobs"]
    service = jobs["service"]
    hoop = service["probes"]["hoop"]
    # Hoop membrane balance with a small correction for the smeared wall
    # and the difference between reference and deformed radius.
    assert hoop == pytest.approx(1.5 * 80000, rel=0.002)
    assert service["probes"]["tip"] == pytest.approx(10.0755e6, rel=1e-5)
    assert service["stability"]["positive_definite"]
    assert len(service["derivatives"]) == 8 and len(service["joints"]) == 2
    assert max(row["normal_gap"] for row in service["joints"]) < 1.0e-12
    assert service["strength"]
    rows = jobs["gauges"]["rows"]
    assert jobs["gauges"]["converged"] == len(rows) == 3
    assert rows[1]["hoop"] == pytest.approx(hoop, rel=1.0e-10)
    assert rows[1]["orders_positive"]
    from tensyl import Probe

    for name in ("stringer_peak", "skin_peak"):
        location = service["peak_locations"][name]
        point = Probe(**location)
        assert point(run.objects["service"]) == pytest.approx(service["probes"][name], rel=1e-10)
        assert rows[1][name] == pytest.approx(service["probes"][name], rel=1e-9)
        assert rows[1][name + ".fiber"] == location["fiber"]
        fixed = run.objects["service"].linearize({name: point}, wrt="pressure")
        row = next(
            x
            for x in service["derivatives"]
            if x["response"] == name and x["variable"] == "pressure"
        )
        assert row["derivative"] == pytest.approx(fixed.jacobian.item(), rel=1e-8)
    assert abs(service["probes"]["stringer_peak"]) >= abs(service["probes"]["tip"])
    assert rows[0]["mass"] < rows[1]["mass"] < rows[2]["mass"]
    search = jobs["vacuum"]
    assert search["search"] == "bracketed" and search["order"] == 5
    assert search["lower"] < 0.55385 < search["upper"]
    assert search["modes"][0]["resolution"][1]["participation"] > 0.99
    q = search["modes"][0]["shape"]
    phi = np.array(q["real"]) + 1j * np.array(q["imaginary"])
    assert phi.shape == (len(search["nodes"]), 3)
    np.testing.assert_allclose(
        (phi * np.exp(5j * 0.42)).real, run.objects["vacuum"].modes[0].at(0.42), atol=1e-14
    )


def test_preserve_successful_answers_and_following_jobs_on_analysis_failure():
    pytest.importorskip("numba")
    data = study.parse(study.example()).model_dump()
    data["jobs"]["service"].update(wrt=["unknown"])
    data["jobs"]["gauges"]["dimensions"]["barrel.skin_thickness"][0] = 0.04
    run = study.run(study.parse(data), jobs=["service", "gauges"])
    report = json.loads(run.json())
    assert report["status"] == "partial"
    assert "vacuum" not in report["jobs"]
    service = report["jobs"]["service"]
    assert service["probes"] and "unknown" in service["error"]["message"]
    rows = report["jobs"]["gauges"]["rows"]
    assert rows[0]["diagnostic"] and rows[0]["hoop"] is None
    assert rows[1]["converged"] and rows[2]["converged"]


def test_coupled_study_rechecks_wider_orders():
    pytest.importorskip("numba")
    spec = study.parse(study.example("bend"))
    run = study.run(spec, jobs="combined")
    job = json.loads(run.json())["jobs"]["combined"]
    assert job["status"] == "computed"
    assert job["probes"]["compression"] < 0.0
    check = job["stability"]
    assert check["dominant_order"] == 7
    assert check["equilibrium_residual"] < 1.0e-6
    assert 0.69 < check["ratio"] < 0.70
    assert len(job["derivatives"]) == 2
