"""Bounded design populations on a shared shell meridian."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from math import prod
from types import MappingProxyType
from typing import TYPE_CHECKING

import numpy as np

from tensyl.walls.population import (
    Population,
    Rows,
    SectionSweep,
    SkinSweep,
    _check_index,
    rows,
    selection,
)
from tensyl.walls.sweep import OrthogridSweep

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.equilibrium import PreparedAssembly


@dataclass(slots=True)
class _Batch:
    ids: np.ndarray
    parts: dict[str, Rows]
    mass: np.ndarray
    error: np.ndarray

    def columns(self):
        return {
            "candidate": self.ids,
            **{
                f"{name}.{key}": data
                for name, block in self.parts.items()
                for key, data in block.dimensions.items()
            },
            "mass": self.mass,
            "valid": self.error == "",
            "diagnostic": self.error.tolist(),
        }


class DesignSweep:
    """One global candidate index across independently sized parts.

    Use PreparedAssembly.designs to construct a sweep. A sweep owns only
    the input axes and section catalogs. Materialize results in chunks.
    """

    def __init__(self, model: PreparedAssembly, parts: Mapping[str, Population]):
        self.model = model
        if not parts:
            raise ValueError("Choose at least one part to vary.")
        for part, source in parts.items():
            if part not in model.assembly.parts:
                raise KeyError(f"Unknown part {part!r}. Choose from {tuple(model.assembly.parts)}.")
            if not isinstance(source, (SkinSweep, OrthogridSweep, SectionSweep)):
                raise TypeError(f"{part!r} requires a skin, orthogrid or prepared section sweep.")
            if len(source) == 0:
                raise ValueError(f"Design population for {part!r} is empty.")
        try:
            self.shape = np.broadcast_shapes(*(p.shape for p in parts.values()))
        except ValueError as exc:
            raise ValueError(
                "Part shapes must broadcast. Use separate axes for a product."
            ) from exc
        self.parts = MappingProxyType(dict(parts))

    def __len__(self) -> int:
        return prod(self.shape)

    def __repr__(self):
        return f"DesignSweep(parts={tuple(self.parts)}, shape={self.shape}, designs={len(self)})"

    def design(self, candidate: int) -> PreparedAssembly:
        """Reconstruct one complete model, including the original physical drawings."""
        _check_index(candidate, len(self))
        return self.model.with_sections(
            {part: selection(source, self.shape, candidate) for part, source in self.parts.items()}
        )

    def _batch(self, ids):
        mass = np.zeros(len(ids))
        error = np.full(len(ids), "", dtype=object)
        parts = {}
        for name, part in self.model.assembly.parts.items():
            if name not in self.parts:
                mass += np.nan if part.mass is None else part.mass
                continue
            data = rows(self.parts[name], self.shape, ids)
            parts[name] = data
            take = (error == "") & (data.diagnostic != "")
            error[take] = name + "." + data.diagnostic[take]
            mass += part.area * data.areal_mass
        mass[error != ""] = np.nan
        return _Batch(ids, parts, mass, error)

    def candidates(self, *, start: int = 0, stop: int | None = None) -> pl.DataFrame:
        """Return IDs, namespaced dimensions, mass, validity and reason over [start,stop).

        Coordinates are C order. A missing density produces a null mass.
        valid refers only to the construction of a physical section.
        """
        import polars as pl

        if stop is None:
            stop = len(self)
        if type(start) is not int or type(stop) is not int or not 0 <= start < stop <= len(self):
            raise ValueError(f"Choose a nonempty candidate interval in [0, {len(self)}).")
        data = self._batch(np.arange(start, stop))
        return pl.DataFrame(data.columns(), nan_to_null=True)
