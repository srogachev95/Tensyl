"""Exercise the compiler boundary in fresh interpreters. Workqueue aborts are fatal."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


def test_base_import_does_not_load_solver_dependencies():
    script = """
import sys, tensyl
loaded = {"numba", "scipy", "polars", "jax"}.intersection(sys.modules)
assert not loaded, loaded
"""
    subprocess.run([sys.executable, "-c", script], check=True)


def test_concurrent_python_threads_share_the_pool(tmp_path):
    pytest.importorskip("numba")
    script = tmp_path / "work.py"
    script.write_text(
        """from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

import numpy as np
from numba import prange
from tensyl.core.compiled import parallel

@parallel
def squares(x):
    y = np.empty_like(x)
    for i in prange(len(x)):
        y[i] = x[i] * x[i]
    return y

ready = Barrier(4)
def work(i):
    ready.wait()
    x = np.arange(1024) + i
    for _ in range(30):
        np.testing.assert_array_equal(squares(x), x * x)

with ThreadPoolExecutor(4) as pool:
    list(pool.map(work, range(4)))
"""
    )
    subprocess.run(
        [sys.executable, script],
        env=dict(os.environ, NUMBA_THREADING_LAYER="workqueue", NUMBA_NUM_THREADS="2"),
        check=True,
        timeout=120,
    )


def test_read_only_package_still_runs(tmp_path):
    pytest.importorskip("numba")
    root = Path(__file__).resolve().parents[1]
    source = tmp_path / "package"
    shutil.copytree(
        root / "src/tensyl", source / "tensyl", ignore=shutil.ignore_patterns("__pycache__")
    )
    module = source / "kernel.py"
    module.write_text(
        """from tensyl.core.compiled import jit

@jit
def ratio(x, y):
    return x / y
"""
    )
    env = dict(os.environ, HOME=str(tmp_path), XDG_CACHE_HOME=str(tmp_path / "cache"))
    env.pop("NUMBA_CACHE_DIR", None)
    directories = [source, *(p for p in source.rglob("*") if p.is_dir())]
    try:
        for directory in directories:
            directory.chmod(0o555)
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                """import math, kernel, tensyl
from pathlib import Path
assert Path(tensyl.__file__).parent.parent == Path.cwd()
assert math.isinf(kernel.ratio(1.0, 0.0))
assert math.isnan(kernel.ratio(0.0, 0.0))
""",
            ],
            cwd=source,
            env=env,
            check=True,
            timeout=120,
        )
        if not os.access(source, os.W_OK):
            assert not list(source.rglob("*.nbc"))
            assert list(tmp_path.rglob("*.nbc"))
    finally:
        for directory in directories:
            directory.chmod(0o755)


def test_edited_helper_invalidates_cached_caller(tmp_path):
    pytest.importorskip("numba")
    package = tmp_path / "src/tensyl"
    package.mkdir(parents=True)
    tests = tmp_path / "tests"
    tests.mkdir()
    shutil.copyfile(Path(__file__).with_name("conftest.py"), tests / "conftest.py")
    (package / "caller.py").write_text(
        """from helper import scale
from tensyl.core.compiled import jit

@jit
def evaluate(x):
    return scale(x)
"""
    )

    def evaluate(factor):
        (package / "helper.py").write_text(
            f"""from tensyl.core.compiled import jit

@jit(inline="always")
def scale(x):
    return x * {factor}
"""
        )
        return subprocess.check_output(
            [
                sys.executable,
                "-B",
                "-c",
                """import sys, runpy
runpy.run_path("tests/conftest.py")
sys.path.insert(0, "src/tensyl")
from caller import evaluate
print(evaluate(4))
""",
            ],
            cwd=tmp_path,
            text=True,
            timeout=120,
        ).strip()

    assert evaluate(2) == "8"
    assert evaluate(3) == "12"


def test_concurrent_tank_sweeps_match_serial():
    pytest.importorskip("numba")
    pytest.importorskip("polars")
    script = """
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
from assembly import cases, population, probes

designs = population(4, 8)
def solve():
    return designs.solve(cases, probes=probes, size=7, orders=range(6))

expected = solve()
assert expected["converged"].all()
ready = Barrier(4)
def repeat(_):
    ready.wait()
    for _ in range(3):
        assert solve().equals(expected)

with ThreadPoolExecutor(4) as workers:
    list(workers.map(repeat, range(4)))
"""
    subprocess.run(
        [sys.executable, "-c", script],
        cwd=Path(__file__).resolve().parents[1] / "benchmarks",
        env=dict(os.environ, NUMBA_NUM_THREADS="2", NUMBA_THREADING_LAYER="workqueue"),
        check=True,
        timeout=240,
    )
