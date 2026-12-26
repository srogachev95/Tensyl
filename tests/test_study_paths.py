"""Exercise the complete path through named regional queries and branch stability."""

import json

import numpy as np
import pytest

from tensyl import study

pytest.importorskip("numba")


def test_land_drawing_reaction_grids_and_trial_orders():
    b = study.prepare(study.parse(study.example("lands")))
    run = study.run(b)
    r = json.loads(run.json())
    assert r["status"] == "computed"
    part = r["assembly"]["parts"]["wall"]
    assert part["land_area"] == pytest.approx(6 * 4 * 162, rel=2.0e-15)
    # Subtract the replaced part of the physical orthogrid by hand.
    volume = 0.1 + 1.2 * (0.1 / 3 + 0.1 / 7 - 0.01 / 21)
    expected = 0.098 * (volume * (2 * np.pi * 107.95 - 24) + 0.325 * 24) * 162
    assert part["mass"] == pytest.approx(expected, rel=5.0e-14)
    assert r["assembly"]["mass"] == part["mass"]
    solve = r["jobs"]["service"]
    spectrum = solve["stability"]
    assert [x["family"] for x in spectrum["families"]] == [0, 1, 2, 3]
    assert spectrum["trial_orders"] == list(range(49))
    assert spectrum["ratio"] == min(x["ratio"] for x in spectrum["families"])
    assert spectrum["family"] == run.checks["service"].family
    assert len(solve["derivatives"]) == 12
    assert solve["derivatives"][0]["variable"] == "wall.land.width"
    pickup = solve["pickup"][2]
    assert pickup["u"] == 0.5 and 2.30 < pickup["pickup"] < 2.32
    assert pickup["land_mean"] * 24 == pytest.approx(pickup["land_force"], rel=1.0e-12)
    assert solve["probes"]["centre"] < solve["probes"]["bay"] < 0
    assert solve["probes"]["rib"] < 0
    spectrum = solve["equilibrium_check"]["spectrum"]
    assert [x["order"] for x in spectrum if not x["retained"]] == [54, 60]
    assert solve["equilibrium_check"]["residual"] > 0.01 > solve["residual"]
    assert solve["stability"]["equilibrium_resolved"]
    assert not solve["equilibrium_check"]["resolved"]
    assert solve["equilibrium_check"]["tolerance"] == 1.0e-5
    from tensyl.study.cli import _summary

    text = _summary(r)
    assert "Family 3" in text and "governing" in text and "Unresolved equilibrium" in text
    assert {row["region"] for row in solve["strength"]} == {"acreage", "land"}
    check = r["jobs"]["proportional"]["linear_buckling"]
    assert check["status"] == "predicted" and check["dominant_order"] == 12
    # NASA/TM-2010-216876 Table 2.1, coarse angular truncation as in weld_lands.py
    assert check["factor"] == pytest.approx(2.693, rel=0.04)
    assert run.checks["proportional"].factor == check["factor"]


def test_trace_with_probes_and_wider_stability():
    source = study.parse(study.example("cap")).model_dump()
    source["jobs"]["snap"]["mode_shapes"] = True
    source["probes"]["skin"] = {"part": "cap", "quantity": "von_mises", "criterion": "max"}
    run = study.run(study.parse(source))
    job = json.loads(run.json())["jobs"]["snap"]
    assert job["status"] == "computed" and job["termination"] == "turn_limit"
    first, second = job["turns"]
    assert first["factor"] > second["factor"]
    assert first["peak_locations"]["skin"]["fiber"] in ("inward", "outward")
    assert first["probes"]["skin"] > 0
    assert all(0 <= p["skin.u"] <= 1 and p["skin.theta"] == 0 for p in job["points"])
    assert first["probes"]["pole"] < second["probes"]["pole"]
    assert job["points"][0]["pole"] == 0
    loss = job["loss"]
    assert loss["status"] == "bracketed" and loss["order"] == 2 and loss["turn"] is None
    assert loss["before"]["factor"] < loss["factor"] < loss["after"]["factor"]
    assert loss["work"][0][0] > 0 > loss["work"][0][1]
    assert run.checks["snap"].factor == loss["factor"]
    assert np.shape(loss["modes"][0]["shape"]["real"]) == (33, 3)
    assert -336000 * loss["factor"] == pytest.approx(-258620, rel=0.0001)
    assert loss["factor"] < second["factor"]


@pytest.mark.parametrize(
    "target,fields,match",
    [
        ("rib", dict(theta=0.0), "outside"),
        ("rib", dict(theta=0.0, region="land"), "rib|beam|member|geometry|recovery|cell"),
        ("service", dict(pickup={"other": [0.5]}), "longitudinal"),
        ("service", dict(check_orders=[0]), "retained"),
        ("service", dict(stability=None), "Cyclic stability"),
        ("proportional", dict(cyclic=True), "Cyclic stability"),
        ("snap", dict(cyclic=True), "Cyclic stability"),
        ("service", dict(linear_buckling=[0]), "linear geometry"),
        ("proportional", dict(linear_buckling=[6]), "zero"),
        ("snap", dict(orders=[1]), "zero"),
        ("snap", dict(orders=None, mode_shapes=True), "orders"),
    ],
)
def test_unavailable_region_or_incompatible_query(target, fields, match):
    data = study.parse(study.example("cap" if target == "snap" else "lands")).model_dump()
    data["probes" if target == "rib" else "jobs"][target].update(fields)
    with pytest.raises(ValueError, match=match):
        study.prepare(study.parse(data))


def test_check_peak_region_and_repeat_the_active_fiber():
    import tensyl as ts

    source = study.parse(study.example("lands")).model_dump()
    spec: dict[str, object] = {"part": "wall", "quantity": "von_mises", "criterion": "max"}
    source["probes"]["hot"] = spec
    with pytest.raises(ValueError, match="region"):
        study.prepare(study.parse(source))
    spec.update(region="land", angles=2)
    with pytest.raises(ValueError, match="angles"):
        study.prepare(study.parse(source))
    spec["angles"] = 48
    source["jobs"]["service"]["wrt"] = ["wall.land.skin_thickness"]
    run = study.run(study.parse(source), jobs="service")
    result = run.report["jobs"]["service"]
    assert result["status"] == "computed"
    p = ts.Probe(**result["peak_locations"]["hot"])
    assert p.region == "land" and p.fiber in ("inward", "outward")
    assert p(run.objects["service"]) == pytest.approx(result["probes"]["hot"], rel=1e-9)
