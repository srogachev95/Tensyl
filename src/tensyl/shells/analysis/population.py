"""Broadcast physical drawings or a catalog of prepared sections over one assembly."""

from __future__ import annotations

from dataclasses import dataclass
from math import prod

import numpy as np

from tensyl.wall import Section, Wall


def _check_index(i: int, count: int):
    if (
        isinstance(i, (bool, np.bool_))
        or not isinstance(i, (int, np.integer))
        or not 0 <= i < count
    ):
        raise IndexError(f"Expected a candidate ID in [0, {count}).")


type Population = Wall | np.ndarray


def population(items):
    if isinstance(items, Wall):
        return items
    table = np.array(items, dtype=object, copy=True)
    if not table.ndim:
        raise TypeError("Choose a Wall or sequence of sections.")
    for i, section in enumerate(table.flat):
        if not isinstance(section, Section) or section.shape:
            raise TypeError(f"Choose a scalar Wall or Section at catalog index {i}.")
        try:
            np.linalg.cholesky(section.abd)
        except np.linalg.LinAlgError as exc:
            raise ValueError(f"Section {i} requires a positive definite elastic ABD.") from exc
    table.setflags(write=False)
    return table


def _indices(shape, local, ids):
    if shape == local:
        return ids
    if prod(local) == 1:
        return np.zeros_like(ids)
    indices = np.unravel_index(ids, shape)[-len(local) :]
    return np.ravel_multi_index(
        tuple(i if n != 1 else np.zeros_like(i) for i, n in zip(indices, local, strict=True)), local
    )


def selection(source, shape, candidate):
    index = int(_indices(shape, source.shape, np.array([candidate]))[0])
    return source.take(index) if isinstance(source, Wall) else source.flat[index]


@dataclass(slots=True)
class Rows:
    dimensions: dict[str, np.ndarray]
    abd: np.ndarray
    thermal: np.ndarray
    expansion: np.ndarray
    areal_mass: np.ndarray
    diagnostic: np.ndarray
    wall: Wall | None = None
    sections: np.ndarray | None = None


def rows(source: Population, shape: tuple[int, ...], ids: np.ndarray) -> Rows:
    """Collect only this chunk. Invalid drawings never enter the shell equations."""
    index = _indices(shape, source.shape, ids)
    count = len(index)
    if isinstance(source, np.ndarray):
        sections = source.flat[index]
        abd = np.stack([s.abd for s in sections])
        expansion = np.array([s.thermal is not None for s in sections])
        thermal = np.stack([np.zeros(6) if s.thermal is None else s.thermal for s in sections])
        area = np.array([s.areal_mass for s in sections], dtype=float)
        return Rows(
            {"choice": index},
            abd,
            thermal,
            expansion,
            area,
            np.full(count, "", object),
            sections=sections,
        )
    wall = source.take(index)
    dimensions = {key: np.broadcast_to(v, (count,)) for key, v in wall.dimensions.items()}
    abd = wall.abd
    thermal = wall.thermal
    known = thermal is not None
    if thermal is None:
        thermal = np.zeros((count, 6))
    mass = wall.areal_mass
    area = np.full(count, np.nan) if mass is None else np.asarray(mass)
    reason = wall.diagnostic.copy()
    usable = np.isfinite(abd).all(axis=(1, 2)) & np.isfinite(thermal).all(axis=1)
    usable &= (np.diagonal(abd, axis1=1, axis2=2) > 0).all(axis=1)
    if mass is not None:
        usable &= np.isfinite(area)
    reason[(reason == "") & ~usable] = "unrepresentable_section"
    return Rows(dimensions, abd, thermal, np.full(count, known), area, reason, wall=wall)
