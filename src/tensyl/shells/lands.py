"""Angular regions on a reference surface of revolution."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Literal

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core._validation import finite_number, positive_number
from tensyl.core.typing import FloatArray
from tensyl.geometry.meridian import CircularArc, meridian
from tensyl.walls.section import PreparedSection
from tensyl.walls.state import _real

if TYPE_CHECKING:
    from tensyl.shells.assembly import Shell

type Region = Literal["land", "acreage"]


@dataclass(frozen=True, slots=True, kw_only=True)
class Land:
    """One or more equally spaced longitudinal bands on a named shell.

    Supply exactly one of width (arc length at each meridian station)
    or span (included angle in radians). The first center is at angle,
    measured along positive azimuth. Every copy replaces the entire
    acreage section inside that band. Both sections use the same datum.
    quadrature is an optional minimum Gauss order across each land.
    """

    section: PreparedSection
    width: float | None = None
    span: float | None = None
    count: int = 1
    angle: float = 0.0
    quadrature: int = 0

    def __post_init__(self):
        if not isinstance(self.section, PreparedSection):
            raise TypeError("Use a prepared section on the shell datum.")
        if type(self.count) is not int or self.count < 1:
            raise ValueError("Choose a positive integer land count.")
        if type(self.quadrature) is not int or self.quadrature < 0:
            raise ValueError("Specify a nonnegative integer quadrature order.")
        if (self.width is None) == (self.span is None):
            raise ValueError("Choose width or span, exactly one.")
        for key in ("width", "span"):
            x = getattr(self, key)
            if x is not None:
                object.__setattr__(self, key, positive_number(x, name=key))
        object.__setattr__(self, "angle", finite_number(self.angle, name="angle") % self.period)
        if self.span is not None and self.span >= self.period:
            raise ValueError("Leave a positive acreage angle between lands.")
        try:
            np.linalg.cholesky(self.section.abd)
        except np.linalg.LinAlgError as exc:
            raise ValueError("A land requires a positive definite elastic ABD.") from exc

    @property
    def period(self) -> float:
        """Angular spacing of neighboring band centers, in radians."""
        return 2 * np.pi / self.count

    @property
    def dimensions(self) -> dict[str, float]:
        """Continuous dimensions at fixed count, including the land stock."""
        if self.width is not None:
            extent = {"width": self.width}
        else:
            assert self.span is not None
            extent = {"span": self.span}
        return {**extent, "angle": self.angle, **self.section.dimensions}

    def resize(self, **dimensions: float) -> Land:
        """Update the strip on the same datum, preserving count and extent convention."""
        if not dimensions or not dimensions.keys() <= self.dimensions.keys():
            raise ValueError(f"Choose at least one dimension from {tuple(self.dimensions)}.")
        drawing = {k: dimensions.pop(k) for k in self.section.dimensions if k in dimensions}
        section = self.section.resize(**drawing) if drawing else self.section
        return replace(self, section=section, **dimensions)

    def aperture(self, radius: ArrayLike) -> FloatArray:
        """Included angle of one band at each radius. Angles are in radians."""
        r = _real(radius, "radius")
        if np.any(r < 0):
            raise ValueError("Use a nonnegative shell radius.")
        if self.span is not None:
            return np.full_like(r, self.span)
        assert self.width is not None
        if np.any(self.period * r <= self.width):
            raise ValueError("Lands overlap or reach a pole. End the part before they meet.")
        return self.width / r

    def _minimum_radius(self, shell):
        s = shell.surface
        locations = [0.0, 1.0]
        if isinstance(s, CircularArc) and s.angle_start < 0 < s.angle_end:
            locations.append(-s.angle_start / (s.angle_end - s.angle_start))
        return float(min(meridian(s, locations).radius))

    def area(self, shell: Shell) -> float:
        """Total replaced reference area over the whole part, counting each band once."""
        self.aperture(self._minimum_radius(shell))
        if self.width is not None:
            return self.count * self.width * shell.arc_length
        assert self.span is not None
        return shell.area * (self.span / self.period)

    def mass(self, shell: Shell) -> float | None:
        """Total mass of the zoned part on the common reference surface."""
        area = self.area(shell)
        left, right = shell.section.areal_mass, self.section.areal_mass
        if left is None or right is None:
            return None
        return left * (shell.area - area) + right * area

    def _distance(self, radius, theta):
        half = self.period / 2
        local = (_real(theta, "theta") - self.angle + half) % self.period - half
        return np.abs(local) - self.aperture(radius) * 0.5

    def contains(self, radius: ArrayLike, theta: ArrayLike):
        """Boolean land membership. Broadcast both inputs and include the two edges."""
        return self._distance(radius, theta) <= self._edge_tol(theta)

    @staticmethod
    def _edge_tol(theta):
        return np.finfo(float).eps * 16 * np.maximum(1.0, np.abs(theta))

    def _region(self, radius, theta, region) -> Region:
        d = self._distance(radius, theta)
        tol = self._edge_tol(theta)
        if region is None:
            inside = d <= tol
            if np.any(inside) and not np.all(inside):
                raise ValueError(
                    "A sample crosses a land. Split with Land.contains or sample each region."
                )
            region = "land" if np.all(inside) else "acreage"
        if region not in ("land", "acreage"):
            raise ValueError("Choose land or acreage.")
        if np.any((d if region == "land" else -d) > tol):
            raise ValueError(f"Station outside the requested {region} region.")
        return region

    def _intervals(self, radius, repeat, region):
        """Centers and included angle on one retained sector, for quadrature and sampling."""
        if self.count % repeat:
            raise ValueError("The equilibrium sector must contain an integer number of lands.")
        centers = self.angle + self.period * np.arange(self.count // repeat)
        width = self.aperture(radius)
        if region == "acreage":
            return centers + self.period / 2, self.period - width
        if region != "land":
            raise ValueError("Choose land or acreage.")
        return centers, width

    def _grid(self, radius, repeat, region, angles):
        """At least four divisions in each strip, including both edges."""
        centers, width = self._intervals(radius, repeat, region)
        n = max(4, int(np.ceil(angles * np.max(width) / (self.period * len(centers)))))
        n += n % 2  # Include the exact strip center as well as both limits.
        # Reuse a single angular basis where the width is constant.
        if np.ptp(width) == 0.0:
            radius = np.ravel(radius)[0]
        return self._points(radius, repeat, region, np.linspace(-1.0, 1.0, n + 1))

    def _points(self, radius, repeat, region, abscissa):
        centers, width = self._intervals(radius, repeat, region)
        theta = centers[:, None] + (0.5 * width[..., None, None]) * abscissa
        return theta.reshape((*np.shape(width), -1))
