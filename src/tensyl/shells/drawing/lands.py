"""Angular regions on a reference surface of revolution."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from math import lcm
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core._validation import finite_number, positive_number
from tensyl.core.typing import FloatArray
from tensyl.geometry.meridian import CircularArc, Cubic, ProfileSlice, meridian
from tensyl.shells.drawing.quadrature import POINTS, WEIGHTS
from tensyl.wall import Section
from tensyl.wall.state import _real

if TYPE_CHECKING:
    from tensyl.shells.drawing.assembly import Shell

type Region = str


@dataclass(frozen=True, slots=True, kw_only=True)
class Pattern:
    """Equally spaced arcs, measured on a reference ring from the first center.

    Use a physical width or an angular span in radians. Increasing angle
    follows the positive azimuth. Use the same drawing for a wall, joint
    or distributed load.
    """

    width: float | None = None
    span: float | None = None
    count: int = 1
    angle: float = 0.0

    def __post_init__(self) -> None:
        if type(self.count) is not int or self.count < 1:
            raise ValueError("Choose a positive integer land count.")
        if (self.width is None) == (self.span is None):
            raise ValueError("Choose width or span, exactly one.")
        for key in ("width", "span"):
            x = getattr(self, key)
            if x is not None:
                object.__setattr__(self, key, positive_number(x, name=key))
        object.__setattr__(self, "angle", finite_number(self.angle, name="angle") % self.period)
        if self.span is not None and self.span >= self.period:
            raise ValueError("Leave a positive acreage angle between lands.")

    @property
    def period(self) -> float:
        """Angular spacing of neighboring band centers, in radians."""
        return 2 * np.pi / self.count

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

    def _distance(self, radius: ArrayLike, theta: ArrayLike):
        half = self.period / 2
        local = (_real(theta, "theta") - self.angle + half) % self.period - half
        return np.abs(local) - self.aperture(radius) * 0.5

    def contains(self, radius: ArrayLike, theta: ArrayLike):
        """Boolean land membership. Broadcast both inputs and include the two edges."""
        return self._distance(radius, theta) <= self._edge_tol(theta)

    @staticmethod
    def _edge_tol(theta: ArrayLike):
        return np.finfo(float).eps * 16 * np.maximum(1.0, np.abs(theta))

    def region(
        self,
        name: str,
        wall: Section,
        *,
        start: float = 0.0,
        end: float = 1.0,
        quadrature: int = 0,
    ) -> Land:
        """Replace the complete wall on these arcs between two part coordinates."""
        return Land(
            name=name,
            wall=wall,
            width=self.width,
            span=self.span,
            angle=self.angle,
            count=self.count,
            start=start,
            end=end,
            quadrature=quadrature,
        )

    def gram(self, radius: np.ndarray | float, orders: tuple[int, ...]):
        """Full-circle mean of indicator × basis × basis transpose.

        Integrate complex exponentials on the active arcs. Product-to-sum
        then gives the mean of each pair of real Fourier test functions,
        including the constant and off-diagonal sine terms.
        """
        n = np.r_[0, np.repeat(orders[1:], 2)].astype(int)
        span = float(self.aperture(radius))
        duty = span / self.period

        def integral(k):
            return (
                duty
                * (k % self.count == 0)
                * np.sinc(k * span / (2 * np.pi))
                * np.exp(1j * k * self.angle)
            )

        total = integral(n[:, None] + n)
        diff = integral(n[:, None] - n)
        sine = (np.arange(len(n)) > 0) & (np.arange(len(n)) % 2 == 0)
        return 0.5 * np.where(
            sine[:, None],
            np.where(sine, (diff - total).real, (total + diff).imag),
            np.where(sine, (total - diff).imag, (diff + total).real),
        )

    def projection(self, radius: np.ndarray | float, orders: tuple[int, ...], measure: str):
        """Mean load coefficients per radian for a total or line intensity."""
        scale = (
            1 / (2 * np.pi)
            if measure == "total"
            else radius * float(self.aperture(radius)) / self.period
        )
        return scale * self.moments(radius, orders)

    def moments(self, radius: np.ndarray | float, orders: tuple[int, ...]):
        """Mean Fourier test functions over all active arcs, including both phases."""
        n = np.asarray(orders[1:], dtype=int)
        span = float(self.aperture(radius))
        scale = np.where(n % self.count == 0, np.sinc(n * span / (2 * np.pi)), 0.0)
        return np.r_[
            1.0,
            np.column_stack(
                (np.cos(n * self.angle) * scale, np.sin(n * self.angle) * scale)
            ).ravel(),
        ]


def _divisions(target, bisect):
    """Keep both edges and the midpoint, then halve the actual spacing."""
    n = max(4, int(np.ceil(target)))
    n += n % 2
    return 2 * n if bisect else n


@dataclass(frozen=True, slots=True, kw_only=True)
class Land(Pattern):
    """A named replacement wall on the common datum, active on [start, end]."""

    wall: Section
    name: str = "land"
    start: float = 0.0
    end: float = 1.0
    quadrature: int = 0

    def __post_init__(self) -> None:
        Pattern.__post_init__(self)
        if not isinstance(self.wall, Section) or self.wall.shape:
            raise TypeError("Use a scalar Wall or Section on the shell datum.")
        if (
            not isinstance(self.name, str)
            or not self.name.strip()
            or self.name == "acreage"
            or "." in self.name
        ):
            raise ValueError("Supply a region name other than acreage without periods.")
        if not 0 <= self.start < self.end <= 1:
            raise ValueError("Use 0 <= start < end <= 1 for a wall region.")
        if type(self.quadrature) is not int or self.quadrature < 0:
            raise ValueError("Specify a nonnegative integer quadrature order.")
        try:
            np.linalg.cholesky(self.wall.abd)
        except np.linalg.LinAlgError as exc:
            raise ValueError("A land requires a positive definite elastic ABD.") from exc

    @property
    def dimensions(self) -> dict[str, float]:
        """Continuous dimensions at fixed count, including the land stock."""
        if self.width is not None:
            extent = {"width": self.width}
        else:
            assert self.span is not None
            extent = {"span": self.span}
        return {**extent, "angle": self.angle, **self.wall.dimensions}

    def resize(self, **dimensions: float) -> Land:
        """Update the strip on the same datum, preserving count and extent convention."""
        if not dimensions or not dimensions.keys() <= self.dimensions.keys():
            raise ValueError(f"Choose at least one dimension from {tuple(self.dimensions)}.")
        drawing = {k: dimensions.pop(k) for k in self.wall.dimensions if k in dimensions}
        wall = self.wall.resize(**drawing) if drawing else self.wall
        return replace(self, wall=wall, **dimensions)

    def clipped(self, a: float, b: float) -> Land | None:
        if self.start >= b or self.end <= a:
            return None
        return replace(
            self, start=(max(a, self.start) - a) / (b - a), end=(min(b, self.end) - a) / (b - a)
        )

    def area(self, shell: Shell) -> float:
        """Area over the active interval. Match the meridian integration of Shell."""

        self.aperture(min_radius(shell, self.start, self.end))
        h = (self.end - self.start) / 2
        pos = meridian(shell.surface, self.start + h * (POINTS + 1))
        return float(
            self.count * h * (WEIGHTS @ (pos.speed * pos.radius * self.aperture(pos.radius)))
        )

    def mass(self, shell: Shell) -> float | None:
        """Total mass of the zoned part on the common reference surface."""
        area = self.area(shell)
        left, right = shell.wall.areal_mass, self.wall.areal_mass
        if left is None or right is None:
            return None
        return left * (shell.area - area) + right * area

    def _intervals(self, radius: np.ndarray | float, repeat: int, region: Region | None):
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

    def _grid(
        self,
        radius: np.ndarray | float,
        repeat: int,
        region: Region | None,
        angles: int,
        *,
        bisect=False,
    ):
        """At least four divisions in each strip, including both edges."""
        centers, width = self._intervals(radius, repeat, region)
        n = _divisions(angles * np.max(width) / (self.period * len(centers)), bisect)
        # Reuse a single angular basis where the width is constant.
        if np.ptp(width) == 0.0:
            radius = np.ravel(radius)[0]
        return self._points(radius, repeat, region, np.linspace(-1.0, 1.0, n + 1))

    def _points(
        self, radius: np.ndarray | float, repeat: int, region: Region | None, abscissa: np.ndarray
    ):
        centers, width = self._intervals(radius, repeat, region)
        theta = centers[:, None] + (0.5 * width[..., None, None]) * abscissa
        return theta.reshape((*np.shape(width), -1))


def min_radius(shell: Shell, a: float, b: float) -> float:
    # Work in the original parameter even on a nested slice.
    surface = shell.surface
    while isinstance(surface, ProfileSlice):
        h = surface.end - surface.start
        a, b = surface.start + h * a, surface.start + h * b
        surface = surface.parent
    points = [a, b]
    if isinstance(surface, Cubic):
        points.extend(u for u in surface.radial_extrema if a < u < b)
    if isinstance(surface, CircularArc) and surface.angle_start < 0 < surface.angle_end:
        points.append(
            np.clip(-surface.angle_start / (surface.angle_end - surface.angle_start), a, b)
        )
    return float(min(meridian(surface, points).radius))


def validate_regions(shell: Shell) -> None:
    seen = {}
    for band in shell.regions:
        if not isinstance(band, Land):
            raise TypeError("Use Pattern.region or Land for each wall region.")
        if band.name in seen:
            raise ValueError(f"Duplicate region {band.name!r}.")
        band.aperture(min_radius(shell, band.start, band.end))
        for other in seen.values():
            a, b = max(band.start, other.start), min(band.end, other.end)
            if a >= b:
                continue
            # The closest pair of centers lies on the joint lattice.
            period = 2 * np.pi / lcm(band.count, other.count)
            gap = abs((band.angle - other.angle + period / 2) % period - period / 2)
            r = min_radius(shell, a, b)
            if gap + 32 * np.finfo(float).eps < (band.aperture(r) + other.aperture(r)) / 2:
                raise ValueError(
                    f"Regions {band.name!r} and {other.name!r} overlap on u={a:g}..{b:g}."
                )
        seen[band.name] = band


def section_at(
    shell: Shell,
    bands: tuple[Land, ...],
    u: np.ndarray,
    radius: np.ndarray | float,
    theta: np.ndarray | float,
    region: Region | None,
) -> tuple[Section, Region | None]:
    if not bands:
        if region is not None:
            raise ValueError("Choose a region only on a part with longitudinal lands.")
        return shell.wall, None
    inside = np.zeros(np.shape(radius), bool)
    chosen = None
    for band in bands:
        active = (u >= band.start) & (u <= band.end)
        safe = np.where(active, radius, 1.0 if band.width is None else 2 * band.width / band.period)
        d = band._distance(safe, theta)
        tol = band._edge_tol(theta)
        hit = active & (d <= tol)
        interior = active & (d < -tol)
        if band.start > 0:
            interior &= u > band.start
        if band.end < 1:
            interior &= u < band.end
        inside |= interior
        if region == band.name or (region is None and chosen is None and np.any(hit)):
            if not np.all(hit):
                raise ValueError(
                    f"Station outside the requested {band.name} region or sample crosses a land."
                )
            chosen = band
    if chosen is not None:
        return chosen.wall, chosen.name
    if region not in (None, "acreage") or np.any(inside):
        raise ValueError(
            "Station outside the requested acreage region. Choose land or acreage or a region."
        )
    return shell.wall, "acreage"


def arcs(bands: Sequence[Land], repeat: int, radius: np.ndarray | float):
    """Ordered, unwrapped centers, edges and the physical region on one sector."""
    period = 2 * np.pi / repeat
    centers = sorted(
        ((band.angle + i * band.period) % period, index)
        for index, band in enumerate(bands)
        for i in range(band.count // repeat)
    )
    for center, index in centers:
        band = bands[index]
        half = band.aperture(radius) / 2
        yield center, center - half, center + half, band


def tiles(
    shell: Shell, repeat: int, region: Region | None, local: np.ndarray, count: int, *, bisect=False
):
    """One sample row per meridional subinterval and contiguous arc.

    Adjacent stock edges are independent traces. Keep the original element
    number for Hermite interpolation even when a strip terminates inside it.
    """
    edges = sorted({u for band in shell.regions for u in (band.start, band.end)} | {0.0, 1.0})
    period = 2 * np.pi / repeat
    rows = []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        bands = [s for s in shell.regions if s.start <= a and b <= s.end]
        nodes = shell.stations
        e = np.flatnonzero((nodes[:-1] < b) & (nodes[1:] > a))
        left, right = nodes[e], nodes[e + 1]
        lo = (np.maximum(left, a) - left) / (right - left)
        hi = (np.minimum(right, b) - left) / (right - left)
        xi = lo[:, None] + (hi - lo)[:, None] * np.linspace(0, 1, local.shape[1])
        if a == 0 and local[0, 0]:
            xi[0, 0] = hi[0] * local[0, 0]
        if b == 1 and local[-1, -1] != 1:
            xi[-1, -1] = lo[-1] + (1 - lo[-1]) * local[-1, -1]
        r = meridian(shell.surface, shell._parameter(e, xi)).radius
        spans = list(arcs(bands, repeat, r))
        if not spans:
            if region == "acreage":
                rows.append((e, xi, np.zeros_like(r), np.full_like(r, period)))
            continue
        for i, (_, start, end, band) in enumerate(spans):
            if region == band.name:
                rows.append((e, xi, start, end))
            if region == "acreage":
                next_edge = spans[(i + 1) % len(spans)][1] + (period if i + 1 == len(spans) else 0)
                if np.max(next_edge - end) > 1e-13:
                    rows.append((e, xi, end, np.maximum(end, next_edge)))
    if not rows:
        raise ValueError(f"No exposed {region} in this part.")
    e, xi, first, last = (np.concatenate(c) for c in zip(*rows, strict=True))
    n = _divisions(count * np.max(last - first) / period, bisect)
    theta = first[..., None] + (last - first)[..., None] * np.linspace(0, 1, n + 1)
    return e, xi, theta


def tiled(shell: Shell) -> bool:
    return len(shell.regions) > 1 or any(b.start or b.end != 1 for b in shell.regions)
