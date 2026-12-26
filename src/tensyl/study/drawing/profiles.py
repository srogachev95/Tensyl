"""Reference stations on a single meridian, independent of element numbering."""

from __future__ import annotations

from functools import cached_property

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from tensyl.geometry.meridian import Cubic, meridian
from tensyl.study.model import _surface


class Profile:
    def __init__(self, spec):
        self.surface = (
            Cubic(tuple(map(tuple, spec.points))) if spec.kind == "cubic" else _surface(spec)
        )
        self.knots = getattr(self.surface, "knots", np.array([0.0, 1.0]))
        if np.any(self(np.linspace(0, 1, 129)).x_u < -1e-12):
            raise ValueError("Use a single-valued axial profile.")

    def __call__(self, u):
        v = np.asarray(u, dtype=float)
        if not np.all((v >= 0) & (v <= 1)):
            raise ValueError("Station outside its part.")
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
