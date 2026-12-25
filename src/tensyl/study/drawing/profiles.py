"""Reference stations on a single meridian, independent of element numbering."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from tensyl.geometry.meridian import Meridian, meridian
from tensyl.study.model import _surface


@dataclass(frozen=True)
class Cubic:
    """Cubic Bézier pieces in the x,r plane, with a common tangent at each knot."""

    points: np.ndarray

    def __post_init__(self):
        p = self.points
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

    @property
    def knots(self):
        return np.linspace(0, 1, (len(self.points) - 1) // 3 + 1)

    def __call__(self, u):
        n = len(self.knots) - 1
        k = np.minimum(np.floor(u * n).astype(int), n - 1)
        t = (u * n - k)[..., None]
        s = 1 - t
        a, b, c, d = (self.points[3 * k + j] for j in range(4))
        p = s**3 * a + 3 * s * s * t * b + 3 * s * t * t * c + t**3 * d
        first = 3 * n * (s * s * (b - a) + 2 * s * t * (c - b) + t * t * (d - c))
        second = 6 * n * n * (s * (c - 2 * b + a) + t * (d - 2 * c + b))
        return Meridian(*(z[..., j] for z in (p, first, second) for j in (0, 1)))


class Profile:
    def __init__(self, spec):
        self.surface = (
            Cubic(np.asarray(spec.points, float)) if spec.kind == "cubic" else _surface(spec)
        )
        self.knots = getattr(self.surface, "knots", np.array([0.0, 1.0]))
        if np.any(self(np.linspace(0, 1, 129)).x_u < -1e-12):
            raise ValueError("Use a single-valued axial profile.")

    def __call__(self, u):
        v = np.asarray(u, dtype=float)
        if not np.all((v >= 0) & (v <= 1)):
            raise ValueError("Station outside its part.")
        if isinstance(self.surface, Cubic):
            return self.surface(v)
        return meridian(self.surface, v)

    def distance(self, u):
        return quad(
            lambda t: float(self(t).speed),
            0,
            u,
            points=self.knots[1:-1],
            epsabs=1e-12,
            epsrel=1e-12,
        )[0]

    @cached_property
    def length(self):
        return self.distance(1.0)

    def locate(self, value, kind="distance"):
        if kind == "u":
            self(value)
            return float(value)
        f = (lambda t: float(self(t).x)) if kind == "x" else self.distance
        if kind == "fraction":
            value *= self.length
        if not 0 <= value <= f(1):
            raise ValueError("Station outside its part.")
        return brentq(lambda t: f(t) - value, 0.0, 1.0)

    def stations(self, features):
        resolved = {"start": 0.0, "end": 1.0}
        visiting = set()

        def resolve(key):
            if key in resolved:
                return resolved[key]
            if key in visiting or key not in features:
                raise ValueError(f"Cyclic or unknown station {key}.")
            visiting.add(key)
            a = features[key]
            if a.relative_to is None:
                u = self.locate(a.value, a.kind)
            else:
                origin = resolve(a.relative_to)
                offset = {
                    "distance": self.distance(origin),
                    "fraction": self.distance(origin) / self.length,
                    "x": float(self(origin).x),
                    "u": origin,
                }[a.kind]
                u = self.locate(offset + a.value, a.kind)
            visiting.remove(key)
            resolved[key] = u
            return u

        if resolved.keys() & features.keys():
            raise ValueError("Reserve start and end for the original part.")
        for key in features:
            resolve(key)
        return resolved
