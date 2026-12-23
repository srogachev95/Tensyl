"""Physical design identity, batching and scalar replays for a common meridian."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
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
    assert (
        not m.designs({"barrel": ts.SkinSweep(SKIN, thickness=[np.nan, -1.0, 0.0])})
        .candidates()["valid"]
        .any()
    )
