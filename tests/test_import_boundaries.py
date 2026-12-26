from __future__ import annotations

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _imports_for(path: Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    imports: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imports.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module is not None:
            imports.add(node.module)
    return imports


def test_geometry_does_not_depend_on_cells_homogenizers_fields_or_adapters() -> None:
    forbidden_prefixes = (
        "tensyl.adapters",
        "tensyl.cells",
        "tensyl.fields",
        "tensyl.homogenizers",
        "tensyl.io",
    )
    geometry_files = sorted((ROOT / "src" / "tensyl" / "geometry").glob("*.py"))

    violations: list[str] = []
    for path in geometry_files:
        for module in _imports_for(path):
            if module.startswith(forbidden_prefixes):
                violations.append(f"{path.relative_to(ROOT)} imports {module}")

    assert violations == []


def test_io_does_not_depend_on_solver_or_optimization_layers() -> None:
    forbidden_prefixes = ("tensyl.adapters", "tensyl.optimize")
    io_files = sorted((ROOT / "src" / "tensyl" / "io").glob("*.py"))

    violations: list[str] = []
    for path in io_files:
        for module in _imports_for(path):
            if module.startswith(forbidden_prefixes):
                violations.append(f"{path.relative_to(ROOT)} imports {module}")

    assert violations == []


def test_jax_imports_stay_in_the_reference_tests() -> None:
    violations = [
        f"{path.relative_to(ROOT)} imports {module}"
        for path in (ROOT / "src").rglob("*.py")
        for module in _imports_for(path)
        if module.partition(".")[0] in {"jax", "jaxlib"}
    ]
    assert violations == []


def test_core_does_not_depend_on_higher_layers() -> None:
    forbidden_prefixes = (
        "tensyl.adapters",
        "tensyl.cells",
        "tensyl.fields",
        "tensyl.geometry",
        "tensyl.homogenizers",
        "tensyl.io",
        "tensyl.materials",
        "tensyl.sections",
    )
    core_files = sorted((ROOT / "src" / "tensyl" / "core").glob("*.py"))

    violations: list[str] = []
    for path in core_files:
        for module in _imports_for(path):
            if module.startswith(forbidden_prefixes):
                violations.append(f"{path.relative_to(ROOT)} imports {module}")

    assert violations == []


def test_wall_needs_only_materials_and_shared_validation():
    import sys

    allowed = {"numpy", "tensyl.materials", "tensyl.core._validation", "tensyl.core.typing"}
    for p in (ROOT / "src/tensyl/wall").glob("*.py"):
        for node in ast.walk(ast.parse(p.read_text())):
            if isinstance(node, ast.ImportFrom) and not node.level:
                assert node.module in allowed or node.module in sys.stdlib_module_names
            if isinstance(node, ast.Import):
                assert all(
                    n.name in allowed or n.name in sys.stdlib_module_names for n in node.names
                )


def test_retired_wall_modules_are_gone():
    package = ROOT / "src/tensyl"
    for name in (
        "walls",
        "sections",
        "homogenizers",
        "cells",
        "workflows",
        "io/legacy",
        "core/constitutive",
        "core/conventions",
        "core/thermal",
        "core/rotations",
        "core/validity",
        "core/validity_checks",
    ):
        assert not (package / name).with_suffix(".py").exists()
        assert not (package / name / "__init__.py").exists()
        retired = "tensyl." + name.replace("/", ".")
        for path in package.rglob("*.py"):
            assert retired not in path.read_text()
