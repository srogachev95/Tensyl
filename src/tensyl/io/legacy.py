"""Read the sampled data from v3 atlases without reinstating a surface model."""

import hashlib
from dataclasses import dataclass
from typing import Any

import numpy as np

from tensyl.core.constitutive import ABDStiffness
from tensyl.core.typing import FloatArray

PARAMETERS = {
    "flat_plate": {"origin", "e1", "e2"},
    "cylinder": {"radius", "length"},
    "sphere": {"radius"},
    "spherical_cap": {"radius", "half_angle_rad"},
    "conical_frustum": {"radius_start", "radius_end", "length"},
    "ellipsoid": {"a", "b", "c"},
}


def _axes(kind, p, u, v):
    """Validate stored axes in the original distance or polar-angle chart."""
    c, s = np.cos(v), np.sin(v)
    if kind == "flat_plate":
        return np.array(p["e1"]), np.array(p["e2"])
    if kind in ("cylinder", "conical_frustum"):
        slope = 0.0
        if kind == "conical_frustum":
            if not 0 <= u <= p["length"]:
                raise ValueError("Invalid axial station.")
            slope = (p["radius_end"] - p["radius_start"]) / p["length"]
        return np.array([1.0, slope * c, slope * s]) / np.hypot(1, slope), np.array([0.0, s, -c])
    if not 0 < u < np.pi or u > p.get("half_angle_rad", np.pi):
        raise ValueError("Invalid polar angle.")
    a, b, h = (p.get(key, 1.0) for key in ("a", "b", "c"))
    e = np.array([a * np.cos(u) * c, b * np.cos(u) * s, -h * np.sin(u)])
    e /= np.linalg.norm(e)
    n = np.cross(e, [-a * s, b * c, 0.0])
    return e, np.cross(n / np.linalg.norm(n), e)


@dataclass(frozen=True, slots=True)
class StoredGrid:
    """Original coordinates, reference chart, local stiffness samples and provenance."""

    surface: dict[str, Any]
    u_values: tuple[float, ...]
    v_values: tuple[float, ...]
    stiffnesses: tuple[tuple[ABDStiffness, ...], ...]
    metadata: dict[str, Any]

    def __post_init__(self):
        for axis in (self.u_values, self.v_values):
            if len(axis) < 2 or not np.all(np.diff(axis) > 0):
                raise ValueError("Grid coordinates must be strictly increasing.")
        if len(self.stiffnesses) != len(self.u_values) or any(
            len(row) != len(self.v_values) for row in self.stiffnesses
        ):
            raise ValueError("Invalid grid shape.")
        for u, row in zip(self.u_values, self.stiffnesses, strict=True):
            for v, value in zip(self.v_values, row, strict=True):
                e1, e2 = _axes(self.surface["kind"], self.surface["parameters"], u, v)
                if not (
                    np.allclose(value.frame.e1, e1, rtol=0, atol=1e-12)
                    and np.allclose(value.frame.e2, e2, rtol=0, atol=1e-12)
                ):
                    raise ValueError("Incompatible sample frame.")
                if value.convention != self.stiffnesses[0][0].convention:
                    raise ValueError("Incompatible sample conventions.")
        recorded = self.metadata.get("sample_digest")
        if recorded is not None and recorded != _sample_digest(
            self.u_values, self.v_values, self.stiffnesses
        ):
            raise ValueError("Atlas sample_digest does not match its numeric samples.")


def _update_hash_with_float64(digest: Any, values: tuple[float, ...] | FloatArray) -> None:
    array = np.ascontiguousarray(values, dtype=np.float64)
    digest.update(array.shape[0].to_bytes(8, byteorder="big", signed=False))
    digest.update(array.tobytes())


def _update_hash_with_text(digest: Any, text: str) -> None:
    encoded = text.encode("utf-8")
    digest.update(len(encoded).to_bytes(8, byteorder="big", signed=False))
    digest.update(encoded)


def _sample_digest(
    u_values: tuple[float, ...],
    v_values: tuple[float, ...],
    stiffnesses: tuple[tuple[ABDStiffness, ...], ...],
) -> str:
    # The digest fingerprints the numeric samples and interpretation metadata,
    # so downstream artifacts can detect stale atlases without storing the whole
    # source field.
    digest = hashlib.sha256()
    _update_hash_with_float64(digest, u_values)
    _update_hash_with_float64(digest, v_values)
    for row in stiffnesses:
        for stiffness in row:
            digest.update(np.ascontiguousarray(stiffness.C8, dtype=np.float64).tobytes())
            _update_hash_with_float64(digest, stiffness.frame.e1)
            _update_hash_with_float64(digest, stiffness.frame.e2)
            _update_hash_with_float64(digest, stiffness.frame.n)
            _update_hash_with_text(digest, stiffness.frame.label)
            for name in stiffness.convention.membrane_order:
                _update_hash_with_text(digest, name)
            for name in stiffness.convention.bending_order:
                _update_hash_with_text(digest, name)
            for name in stiffness.convention.shear_order:
                _update_hash_with_text(digest, name)
            digest.update(b"\x01" if stiffness.convention.engineering_shear else b"\x00")
            _update_hash_with_text(digest, stiffness.convention.reference_surface)
            _update_hash_with_text(digest, stiffness.convention.normal_positive)
            digest.update(b"\x00" if stiffness.areal_mass is None else b"\x01")
            if stiffness.areal_mass is not None:
                digest.update(np.float64(stiffness.areal_mass).tobytes())
    return digest.hexdigest()
