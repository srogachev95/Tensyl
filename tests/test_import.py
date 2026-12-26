from __future__ import annotations

import importlib.util

import pytest

import tensyl


def test_package_exposes_version() -> None:
    assert isinstance(tensyl.__version__, str)
    assert tensyl.__version__


def test_import_needs_only_base_dependencies():
    import subprocess
    import sys

    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
import tensyl as ts
s = ts.Wall(ts.Sheet(.1, ts.IsotropicMaterial(100., .2)))
assert s.abd.shape == (6,6) and s.shear.shape == (2,)
assert not {'jax','numba','polars','scipy'}.intersection(sys.modules)
assert '__getattr__' not in vars(ts)
""",
        ],
        check=True,
    )
    assert all(hasattr(tensyl, k) for k in tensyl.__all__)


def test_top_level_compatibility_shims_are_not_packaged() -> None:
    assert importlib.util.find_spec("tensyl.constitutive") is None
    assert importlib.util.find_spec("tensyl.conventions") is None
    assert importlib.util.find_spec("tensyl.laminates") is None
    assert importlib.util.find_spec("tensyl.rotations") is None
    assert importlib.util.find_spec("tensyl.typing") is None


def test_unused_protocol_aliases_are_gone() -> None:
    for module_name in ("tensyl", "tensyl.core"):
        module = importlib.import_module(module_name)
        for name in ("ConstitutiveModel", "LinearModel"):
            assert not hasattr(module, name)


def test_public_shell_types_resolve():
    pytest.importorskip("numba")
    for name in tensyl.shells.__all__:
        assert getattr(tensyl.shells, name).__name__ == name
