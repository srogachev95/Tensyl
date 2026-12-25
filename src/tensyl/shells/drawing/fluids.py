"""Pressure data for a stage. All numbers use one coherent force, length and time system."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from tensyl.core._validation import finite_number, nonnegative_number, positive_number


@dataclass(frozen=True, slots=True, kw_only=True)
class Profile:
    """Pressure samples at reference axial stations, or constant intervals.

    Supply one value per station for linear interpolation, one fewer for
    constant spans. The right side owns an interior jump. No extrapolation.
    """

    stations: tuple[float, ...]
    values: tuple[float, ...]

    def __post_init__(self) -> None:
        x = np.asarray(self.stations, float)
        y = np.asarray(self.values, float)
        if (
            x.ndim != 1
            or y.ndim != 1
            or len(x) < 2
            or len(y) not in (len(x), len(x) - 1)
            or not np.all(np.diff(x) > 0)
            or not np.isfinite(x).all()
            or not np.isfinite(y).all()
        ):
            raise ValueError("Use increasing finite stations and point or interval pressures.")
        object.__setattr__(self, "stations", tuple(x))
        object.__setattr__(self, "values", tuple(y))

    def __call__(self, x: np.ndarray | float):
        t = np.asarray(x, float)
        if np.any((t < self.stations[0]) | (t > self.stations[-1])):
            raise ValueError("Pressure profile does not cover the reference stations.")
        if len(self.values) == len(self.stations):
            return np.interp(t, self.stations, self.values)
        i = np.searchsorted(self.stations[1:-1], t, side="right")
        return np.array(self.values)[i]


@dataclass(frozen=True, slots=True, kw_only=True)
class Pressure:
    """Prescribed face pressure at a spatial reference station and signed dp/dx.

    Use a gradient for a completely full tank. Alternatively give an
    absolute profile or ullage plus a directly specified head.
    """

    pressure: float = 0.0
    gradient: float = 0.0
    reference: float = 0.0
    head: float | Profile | None = None
    profile: Profile | None = None

    def __post_init__(self) -> None:
        for k in ("pressure", "gradient", "reference"):
            finite_number(getattr(self, k), name=k)
        if self.head is not None and self.gradient:
            raise ValueError("A prescribed head replaces the pressure gradient.")
        if self.profile is not None and (self.head is not None or self.pressure or self.gradient):
            raise ValueError("Use a total profile or separate head and base pressure.")
        if self.head is not None and not isinstance(self.head, Profile):
            nonnegative_number(self.head, name="head")

    def at(self, x: np.ndarray | float, x0: np.ndarray | float):
        if self.profile is not None:
            return self.profile(x0)
        head = self.head(x0) if isinstance(self.head, Profile) else (self.head or 0.0)
        return self.pressure + head + self.gradient * (x - self.reference)


@dataclass(frozen=True, slots=True, kw_only=True)
class Fill:
    """Partly filled cavity with constant density and controlled gas pressure.

    MIT 2.016 Hydrodynamics, Reading 2 (2005), hydrostatics. Positive
    effective axial acceleration settles liquid toward smaller x.
    """

    density: float
    ullage_pressure: float
    mass: float | None = None
    volume: float | None = None
    fraction: float | None = None

    def __post_init__(self) -> None:
        positive_number(self.density, name="density")
        finite_number(self.ullage_pressure, name="ullage_pressure")
        entries = [v for v in (self.mass, self.volume, self.fraction) if v is not None]
        if len(entries) != 1:
            raise ValueError("Specify exactly one of mass, volume or fraction.")
        nonnegative_number(entries[0], name="propellant quantity")
        if self.fraction is not None and self.fraction >= 1:
            raise ValueError("For a full tank prescribe Pressure instead of Fill.")

    def inventory(self, capacity: float):
        if self.fraction is not None:
            return self.fraction * capacity
        if self.mass is not None:
            return self.mass / self.density
        return self.volume


class InventoryError(ValueError):
    """The specified inventory no longer admits a free surface."""
