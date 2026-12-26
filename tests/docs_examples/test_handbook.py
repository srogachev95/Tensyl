"""Check the actual scripts included in the engineering handbook."""

from __future__ import annotations

import runpy
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "docs" / "examples" / "scripts"


def test_walkthrough_matches_skin_and_smeared_blade_formulas(tmp_path: Path) -> None:
    example = runpy.run_path(str(SCRIPTS / "walkthrough.py"))
    skin, result = example["skin"], example["result"]
    E, nu, t, h, web = 70e9, 0.33, 0.002, 0.025, 0.002
    area, z = h * web, (t + h) / 2
    assert skin.A[0, 0] == pytest.approx(E * t / (1 - nu**2))
    assert skin.D[0, 0] == pytest.approx(E * t**3 / (12 * (1 - nu**2)))
    assert result.A[0, 0] - skin.A[0, 0] == pytest.approx(E * area / 0.1)
    assert result.B[0, 0] == pytest.approx(E * area * z / 0.1)
    assert result.D[0, 0] - skin.D[0, 0] == pytest.approx(E * (web * h**3 / 12 + area * z**2) / 0.1)
    assert result.areal_mass == pytest.approx(
        2700 * (t + area / 0.1 + area / 0.15 - area * web / (0.1 * 0.15))
    )
    state = example["state"]
    np.testing.assert_allclose(state.load_split().sum(0), [1e4, 0, 0, 0, 0, 0], atol=1e-10)
    assert state.curvature[0] < 0
    saved = example["save_result"](tmp_path / "panel.json")
    assert saved.layers == result.layers
    np.testing.assert_array_equal(saved.abd, result.abd)


def test_printed_walkthrough_values_come_from_the_example() -> None:
    renderer = runpy.run_path(str(SCRIPTS / "render_handbook.py"))
    for filename, text in renderer["render_tables"]().items():
        assert (ROOT / "docs" / "includes" / filename).read_text() == text


def test_material_and_section_examples() -> None:
    example = runpy.run_path(str(SCRIPTS / "materials_sections.py"))
    np.testing.assert_allclose(example["symmetric"].B, 0, atol=1e-10)
    assert abs(example["unsymmetric"].B[0, 0]) > 1000
    np.testing.assert_allclose(example["free_strain"][:2], 23e-6 * 50)
    np.testing.assert_allclose(example["free_strain"][2:], 0, atol=1e-14)
    laminate = example["symmetric"]
    added = example["panel"].A[0, 0] - laminate.A[0, 0]
    assert added == pytest.approx(0.025 / 0.1 / np.linalg.inv(laminate.A)[0, 0])


def test_pattern_sweep_and_export():
    example = runpy.run_path(str(SCRIPTS / "panel_workflows.py"))
    for row in example["rows"]:
        spacing = row["spacing"]
        expected_mass = 2700 * (0.002 + 0.025 * (1 - (1 - 0.002 / spacing) * (1 - 0.002 / 0.15)))
        assert row["areal_mass"] == pytest.approx(expected_mass)
        assert row["A11"] == pytest.approx(70e9 * (0.002 / (1 - 0.33**2) + 0.025 * 0.002 / spacing))
    D = example["stiffness"].D
    assert example["Dbar_xy"] == pytest.approx(2 * D[0, 1] + 4 * D[2, 2])
    assert "*TRANSVERSE SHEAR STIFFNESS" in example["keywords"]


def test_readme_runs_the_same_skin_example() -> None:
    readme = (ROOT / "README.md").read_text()
    model, readme = readme.split("## Standalone section calculator", 1)
    assert (
        model.split("```python\n", 1)[1].split("```", 1)[0].strip()
        == (SCRIPTS / "tank.py").read_text().strip()
    )
    displayed = readme.split("```python\n", 1)[1].split("```", 1)[0].strip()
    source = (SCRIPTS / "walkthrough.py").read_text()
    snippet = source.split("# --8<-- [start:skin]\n", 1)[1].split("# --8<-- [end:skin]", 1)[0]
    assert displayed == snippet.strip()
    example = runpy.run_path(str(SCRIPTS / "walkthrough.py"))
    assert example["skin"].areal_mass == pytest.approx(5.4)
