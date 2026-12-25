"""Invalidate compiled callers when a helper in another module changes."""

import hashlib
import os
import tempfile
from pathlib import Path


def _cache_directory():
    root = Path(__file__).resolve().parents[1] / "src/tensyl"
    digest = hashlib.sha256()
    for path in sorted(root.rglob("*.py")):
        digest.update(path.relative_to(root).as_posix().encode())
        digest.update(hashlib.sha256(path.read_bytes()).digest())
    user = os.getuid() if hasattr(os, "getuid") else "local"
    cache = Path(tempfile.gettempdir()) / f"tensyl-numba-{user}"
    cache.mkdir(mode=0o700, exist_ok=True)
    if hasattr(os, "getuid") and (cache.stat().st_uid != user or cache.stat().st_mode & 0o077):
        raise PermissionError(f"Expected a private test cache in {cache}")
    return cache / digest.hexdigest()


os.environ["NUMBA_CACHE_DIR"] = str(_cache_directory())
