"""Bounded meridians of revolution about the x axis."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core._validation import finite_number, nonnegative_number, positive_number
from tensyl.core.typing import FloatArray
from tensyl.geometry.surfaces import ConicalFrustum, Cylinder, Sphere, SphericalCap


@dataclass(frozen=True, slots=True, kw_only=True)
class EllipsoidalHead:
    """A bounded end of an ellipsoid of revolution.

    Radius is the equatorial radius. Depth is the uncut pole-to-equator
    distance. A nonzero cut_radius removes the pole. At end='start' the
    small circle comes first. At end='end' it comes last.
    """

    radius: float
    depth: float
    end: Literal["start", "end"]
    cut_radius: float = 0.0

    def __post_init__(self) -> None:
        for name in ("radius", "depth"):
            object.__setattr__(self, name, positive_number(getattr(self, name), name=name))
        object.__setattr__(
            self, "cut_radius", nonnegative_number(self.cut_radius, name="cut_radius")
        )
        if self.cut_radius >= self.radius:
            raise ValueError("cut_radius must be smaller than the equatorial radius.")
        if self.end not in ("start", "end"):
            raise ValueError("Place the head at end='start' or end='end'.")


@dataclass(frozen=True, slots=True, kw_only=True)
class CircularArc:
    """Circular meridian from one tangent angle to another, in radians.

    Radius is the positive radius of the generating circle. Tangent angle
    is measured from +x toward increasing shell radius. Both signs of
    turning are allowed. A tangent ogive has a horizontal tangent at the
    cylinder and turns toward the axis. Truncate it before the sharp tip.
    """

    radius_start: float
    radius: float
    angle_start: float
    angle_end: float

    def __post_init__(self) -> None:
        for name in ("radius_start", "radius"):
            object.__setattr__(self, name, positive_number(getattr(self, name), name=name))
        for name in ("angle_start", "angle_end"):
            angle = finite_number(getattr(self, name), name=name)
            if abs(angle) > np.pi / 2:
                raise ValueError("Arc tangents must be between -pi/2 and pi/2.")
            object.__setattr__(self, name, angle)
        if self.angle_start == self.angle_end:
            raise ValueError("Use a cylinder or frustum for equal tangent angles.")
        # On a concave arc an interior horizontal tangent can be a minimum.
        delta = self.angle_end - self.angle_start
        for angle in (
            self.angle_end,
            np.clip(
                0.0, min(self.angle_start, self.angle_end), max(self.angle_start, self.angle_end)
            ),
        ):
            dr = self.radius * np.sign(delta) * (np.cos(self.angle_start) - np.cos(angle))
            if self.radius_start + dr <= 1.0e-14 * self.radius_start:
                raise ValueError("The arc reaches the axis. Truncate before the tip.")


@dataclass(frozen=True, slots=True)
class ProfileSlice:
    """Preserve exact geometry when a test spans only part of a meridian."""

    parent: Profile
    start: float
    end: float


type Profile = (
    Cubic
    | ProfileSlice
    | Cylinder
    | ConicalFrustum
    | EllipsoidalHead
    | CircularArc
    | Sphere
    | SphericalCap
)


@dataclass(frozen=True, slots=True, eq=False)
class Meridian:
    """Positions and derivatives at one or many part coordinates.

    x starts at zero. The suffixes u and uu denote first and second
    derivatives with respect to the normalized part parameter. The
    frame uses (increasing meridian, negative azimuth, outward).
    """

    x: FloatArray
    radius: FloatArray
    x_u: FloatArray
    radius_u: FloatArray
    x_uu: FloatArray
    radius_uu: FloatArray

    @property
    def speed(self) -> FloatArray:
        """Meridional distance per unit parameter."""
        return np.hypot(self.x_u, self.radius_u)

    @property
    def tangent(self) -> FloatArray:
        """Unit tangent in the axial and radial directions."""
        return np.stack((self.x_u, self.radius_u), axis=-1) / self.speed[..., None]

    @property
    def normal(self) -> FloatArray:
        """Outward unit normal in the axial and radial directions."""
        return np.stack((-self.radius_u, self.x_u), axis=-1) / self.speed[..., None]

    @property
    def curvature(self) -> FloatArray:
        """Signed principal curvatures, with the smooth limit at a pole.

        Project each second derivative of the surface onto the outward
        normal and divide by its first fundamental form coefficient.
        A convex sphere has both curvatures negative.
        """
        j = self.speed
        km = (self.x_u * self.radius_uu - self.radius_u * self.x_uu) / j**3
        kh = np.divide(-self.x_u, self.radius * j, out=np.array(km), where=self.radius > 0)
        return np.stack((km, kh), axis=-1)


@dataclass(frozen=True, slots=True)
class Cubic:
    """Cubic Bézier pieces in the x,r plane, with a common tangent at each knot."""

    points: tuple[tuple[float, float], ...]
    radial_extrema: tuple[float, ...] = field(init=False, repr=False)

    def __post_init__(self):
        p = np.asarray(self.points, dtype=float)
        if p.ndim != 2 or p.shape[1] != 2 or not np.isfinite(p).all():
            raise ValueError("Supply finite axial and radial coordinates.")
        object.__setattr__(self, "points", tuple((float(x), float(r)) for x, r in p))
        extrema = []
        if len(p) < 4 or (len(p) - 1) % 3 or p[0, 0] != 0:
            raise ValueError("Start at x=0 and give 3n+1 Bézier control points.")
        for i in range(0, len(p) - 1, 3):
            a, b, c, d = p[i : i + 4]
            if i and (not np.allclose(a - p[i - 1], b - a, rtol=1e-10, atol=0)):
                raise ValueError("Match the tangent vectors on either side of each knot.")
            x, r = [
                np.polynomial.Polynomial(v)
                for v in np.stack(
                    [a, 3 * (b - a), 3 * (a - 2 * b + c), d - 3 * c + 3 * b - a], axis=-1
                )
            ]

            def interior(poly):
                return [k.real for k in poly.roots() if k.imag == 0 and 0 < k.real < 1]

            extrema.extend((i + 3 * t) / (len(p) - 1) for t in interior(r.deriv()))
            dx = x.deriv()
            if min(dx(np.array([0, 1, *interior(dx.deriv())]))) < 0 or a[0] >= d[0]:
                raise ValueError("A wet meridian must advance in x.")
            if min(r(np.array([0, 1, *interior(r.deriv())]))) < 0:
                raise ValueError("Negative radius on a cubic.")
            for t in [0, 1, *interior(r.deriv()), *interior(dx)]:
                pole = (i == 0 and t == 0) or (i == len(p) - 4 and t == 1)
                if r(t) <= 1e-13 and (not pole or abs(dx(t)) > 1e-12):
                    raise ValueError("Use positive interior radii and a radial tangent at poles.")
                if np.hypot(dx(t), r.deriv()(t)) < 1e-13:
                    raise ValueError("A cubic has zero speed.")

        object.__setattr__(self, "radial_extrema", tuple(extrema))

    def pieces(self):
        """Put each join at a part boundary, resetting only the axial origin."""
        return tuple(
            Cubic(tuple((x - self.points[i][0], r) for x, r in self.points[i : i + 4]))
            for i in range(0, len(self.points) - 1, 3)
        )

    @property
    def knots(self):
        return np.linspace(0, 1, (len(self.points) - 1) // 3 + 1)

    def __call__(self, u):
        n = (len(self.points) - 1) // 3
        k = np.minimum(np.floor(u * n).astype(int), n - 1)
        t = (u * n - k)[..., None]
        s = 1 - t
        points = np.asarray(self.points)
        a, b, c, d = (points[3 * k + j] for j in range(4))
        p = s**3 * a + 3 * s * s * t * b + 3 * s * t * t * c + t**3 * d
        first = 3 * n * (s * s * (b - a) + 2 * s * t * (c - b) + t * t * (d - c))
        second = 6 * n * n * (s * (c - 2 * b + a) + t * (d - 2 * c + b))
        return Meridian(*(z[..., j] for z in (p, first, second) for j in (0, 1)))


def _sweep_angle(surface: Profile) -> float:
    """Absolute angular range of the generating parameter, zero for a line."""
    if isinstance(surface, ProfileSlice):
        return (surface.end - surface.start) * _sweep_angle(surface.parent)
    if isinstance(surface, EllipsoidalHead):
        return float(np.arccos(surface.cut_radius / surface.radius))
    if isinstance(surface, CircularArc):
        return abs(surface.angle_end - surface.angle_start)
    if isinstance(surface, Sphere):
        return float(np.pi)
    if isinstance(surface, SphericalCap):
        return surface.half_angle_rad
    return 0.0


def meridian(surface: Profile, u: ArrayLike) -> Meridian:
    """Evaluate a bounded profile at u in [0,1], preserving all input axes.

    Lines are linear in axial distance. Heads and arcs are linear in
    generating angle. The meridian of a sphere runs from the start pole
    to the end pole. A SphericalCap starts at the first pole. Derivatives
    use the exact line, circle, ellipse or cubic Bézier curve. Cubic
    pieces have equal parameter spans. A knot takes the right curvature.
    """
    raw = np.asarray(u)
    if raw.dtype.kind not in "iuf":
        raise ValueError("u must contain real numbers.")
    v = np.asarray(raw, dtype=float)
    if not np.all((v >= 0.0) & (v <= 1.0)):
        raise ValueError("Use a normalized part coordinate u between 0 and 1 inclusive.")
    if isinstance(surface, Cubic):
        return surface(v)
    if isinstance(surface, ProfileSlice):
        a = surface.start
        h = surface.end - a
        g = meridian(surface.parent, np.where(v == 1, surface.end, a + h * v))
        return Meridian(
            g.x - meridian(surface.parent, a).x,
            g.radius,
            h * g.x_u,
            h * g.radius_u,
            h * h * g.x_uu,
            h * h * g.radius_uu,
        )
    if isinstance(surface, (Cylinder, ConicalFrustum)):
        length = surface.length
        a, b = (
            (surface.radius, surface.radius)
            if isinstance(surface, Cylinder)
            else (surface.radius_start, surface.radius_end)
        )
        zero = np.zeros_like(v)
        return Meridian(length * v, a + (b - a) * v, zero + length, zero + (b - a), zero, zero)
    if isinstance(surface, CircularArc):
        change = surface.angle_end - surface.angle_start
        angle = surface.angle_start + change * v
        length = surface.radius * abs(change)
        factor = surface.radius * np.sign(change)
        # Half-angle identities retain precision on a short arc.
        step = 2 * factor * np.sin(change * v / 2)
        half = surface.angle_start + change * v / 2
        x = step * np.cos(half)
        r = surface.radius_start + step * np.sin(half)
        return Meridian(
            x,
            r,
            length * np.cos(angle),
            length * np.sin(angle),
            -length * change * np.sin(angle),
            length * change * np.cos(angle),
        )
    if isinstance(surface, EllipsoidalHead):
        a = surface.radius
        b = surface.depth
        angle = _sweep_angle(surface)
        start = -angle if surface.end == "start" else 0.0
    elif isinstance(surface, (Sphere, SphericalCap)):
        a = b = surface.radius
        angle = _sweep_angle(surface)
        start = -np.pi / 2
    else:
        raise TypeError("Expected a bounded surface of revolution.")
    phi = start + angle * v
    c = np.where(abs(phi) == np.pi / 2, 0.0, np.cos(phi))
    s = np.sin(phi)
    x = 2 * b * np.cos(start + angle * v / 2) * np.sin(angle * v / 2)
    radius = a * c
    if isinstance(surface, EllipsoidalHead):
        radius = np.where(v == (0.0 if surface.end == "start" else 1.0), surface.cut_radius, radius)
    return Meridian(
        x, radius, angle * b * c, -angle * a * s, -(angle**2) * b * s, -(angle**2) * a * c
    )
