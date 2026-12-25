"""Broadcast physical drawings or a catalog of prepared sections over one assembly."""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import prod

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core.validity import ValidityContext
from tensyl.walls.drawing import Orthogrid, Skin
from tensyl.walls.section import PreparedSection, prepare
from tensyl.walls.sweep import (
    _DIMENSIONS,
    _METRICS,
    OrthogridSweep,
    _axis,
    _diagnose,
    _matrix,
    _metrics,
)


def _check_index(i: int, count: int):
    if (
        isinstance(i, (bool, np.bool_))
        or not isinstance(i, (int, np.integer))
        or not 0 <= i < count
    ):
        raise IndexError(f"Expected a candidate ID in [0, {count}).")


class SkinSweep:
    """Broadcast gauge and signed midplane offset on a fixed reference surface.

    Unspecified dimensions retain the nominal drawing value. To keep the
    outer face at z, pass thickness=t and offset=z-t/2 together.
    """

    __slots__ = ("_wall", "_thickness", "_offset")

    def __init__(
        self, wall: Skin, *, thickness: ArrayLike | None = None, offset: ArrayLike | None = None
    ):
        if not isinstance(wall, Skin):
            raise TypeError("Use a Skin as the sweep baseline.")
        if isinstance(wall.material, tuple):
            raise ValueError("Use SectionSweep to vary a laminate ply stack.")
        self._wall = wall
        t = _axis(thickness, wall.thickness, "thickness")
        z = _axis(offset, wall.offset, "offset")
        shape = np.broadcast_shapes(t.shape, z.shape)
        self._thickness = np.broadcast_to(t, shape)
        self._offset = np.broadcast_to(z, shape)

    @property
    def shape(self) -> tuple[int, ...]:
        return self._thickness.shape

    def __len__(self) -> int:
        return self._thickness.size

    def design(self, candidate: int) -> Skin:
        """Reconstruct a physical sheet at the zero-based local index."""
        _check_index(candidate, len(self))
        return replace(
            self._wall,
            thickness=float(self._thickness.flat[candidate]),
            offset=float(self._offset.flat[candidate]),
        )


class SectionSweep:
    """Compare a supplied array of independently prepared sections of any topology."""

    __slots__ = ("_sections",)

    def __init__(self, sections):
        table = np.array(sections, dtype=object, copy=True)
        for i, section in enumerate(table.flat):
            if not isinstance(section, PreparedSection):
                raise TypeError(f"Use ts.prepare(wall) at catalog index {i}.")
            try:
                np.linalg.cholesky(section.abd)
            except np.linalg.LinAlgError as exc:
                raise ValueError(f"Section {i} requires a positive definite elastic ABD.") from exc
        table.setflags(write=False)
        self._sections = table

    @property
    def shape(self) -> tuple[int, ...]:
        return self._sections.shape

    def __len__(self) -> int:
        return self._sections.size

    def design(self, candidate: int) -> PreparedSection:
        _check_index(candidate, len(self))
        return self._sections.flat[candidate]


type Population = SkinSweep | OrthogridSweep | SectionSweep


def _indices(shape, local, ids):
    if shape == local:
        return ids
    if prod(local) == 1:
        return np.zeros_like(ids)
    indices = np.unravel_index(ids, shape)[-len(local) :]
    return np.ravel_multi_index(
        tuple(i if n != 1 else np.zeros_like(i) for i, n in zip(indices, local, strict=True)), local
    )


def selection(
    source: Population,
    shape: tuple[int, ...],
    candidate: int,
    *,
    context: ValidityContext | None = None,
) -> PreparedSection:
    """Recover the original physical section with full diagnostics at one global ID."""
    i = int(_indices(shape, source.shape, np.array([candidate]))[0])
    if isinstance(source, SectionSweep):
        return source.design(i)
    return prepare(source.design(i), context=context)


@dataclass(slots=True)
class Rows:
    dimensions: dict[str, np.ndarray]
    abd: np.ndarray
    thermal: np.ndarray
    expansion: np.ndarray
    areal_mass: np.ndarray
    diagnostic: np.ndarray
    wall: Skin | Orthogrid | None = None
    sections: np.ndarray | None = None


def rows(source: Population, shape: tuple[int, ...], ids: np.ndarray) -> Rows:
    """Collect only this chunk. Invalid drawings never enter the shell equations."""
    index = _indices(shape, source.shape, ids)
    count = len(index)
    if isinstance(source, SectionSweep):
        sections = source._sections.flat[index]
        abd = np.stack([s.abd for s in sections])
        expansion = np.array([s.thermal is not None for s in sections])
        thermal = np.stack(
            [
                np.zeros(6) if s.thermal is None else s.thermal.equivalent_load(1.0)[:6]
                for s in sections
            ]
        )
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
    wall = source._wall
    material = wall.material
    assert not isinstance(material, tuple)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore", under="ignore"):
        if isinstance(source, SkinSweep):
            t = source._thickness.flat[index]
            reason = np.full(count, "", object)
            reason[t <= 0] = "thickness_nonpositive"
            reason[~np.isfinite(t)] = "thickness_nonfinite"
            z = source._offset.flat[index]
            reason[~np.isfinite(z)] = "offset_nonfinite"
            dimensions = {"thickness": t, "offset": z}
            layer = t[:, None, None] * material.plane_stress_stiffness()
            abd = np.zeros((count, 6, 6))
            abd[:, :3, :3] = layer
            offset = z[:, None, None]
            abd[:, :3, 3:] = abd[:, 3:, :3] = offset * layer
            abd[:, 3:, 3:] = layer * (t[:, None, None] ** 2 / 12 + offset**2)
            area = np.full(count, np.nan) if material.density is None else material.density * t
        else:
            values = tuple(a.flat[index] for a in source._axes)
            reason = _diagnose(values)
            dimensions = dict(zip(_DIMENSIONS, values, strict=True))
            data = _metrics(source._wall, values, _METRICS)
            data["valid"] = reason == ""
            abd = _matrix(data)
            area = data["areal_mass"]
        thermal = np.zeros((count, 6))
        alpha = material.alpha
        if alpha is not None:
            thermal = alpha * (abd[:, :, 0] + abd[:, :, 1])
        usable = np.isfinite(abd).all(axis=(1, 2)) & np.isfinite(thermal).all(axis=1)
        usable &= (np.diagonal(abd, axis1=1, axis2=2) > 0).all(axis=1)
        if material.density is not None:
            usable &= np.isfinite(area)
        reason[(reason == "") & ~usable] = "unrepresentable_section"
    return Rows(
        dimensions, abd, thermal, np.full(count, alpha is not None), area, reason, wall=wall
    )
