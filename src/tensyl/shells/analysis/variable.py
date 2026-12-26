"""Smooth drawing changes in the same discrete Fourier space."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

from tensyl.core._validation import finite_number, positive_number


def _base(model):
    return model.base


def _topology(model):
    """Check correspondence of every free coordinate and physical feature."""
    try:
        base = model.base
        graph = model.is_graph
        mesh = base._mesh
    except AttributeError as exc:
        raise TypeError("build must return a prepared assembly or its Fourier model.") from exc
    if graph:
        raise TypeError("build must return a prepared assembly or its Fourier model.")
    lands = getattr(model, "regions", {})

    def features(section):
        return (
            type(section),
            getattr(section, "datum", None),
            tuple((s.layer, type(s.part), s.part.name) for s in getattr(section, "strips", ())),
        )

    return (
        base.start,
        base.end,
        base.supports,
        mesh.quadrature,
        tuple(
            (name, type(p.surface), p.elements, p.cluster, features(p.wall))
            for name, p in base.assembly.parts.items()
        ),
        getattr(model, "orders", ()),
        getattr(model, "angles", None),
        {
            k: (v.count, v.width is None, v.start, v.end, v.quadrature, features(v.wall))
            for k, v in lands.items()
        },
    )


def _matches(model, other):
    if model is other:
        return True
    if _topology(model) != _topology(other):
        return False
    a, b = _base(model).assembly, _base(other).assembly
    if a.pressure_offset != b.pressure_offset:
        return False

    def same_array(a, b):
        if a is None or b is None:
            return a is b
        return np.array_equal(a, b)

    def same(x, y):
        return (
            getattr(x, "layers", None) == getattr(y, "layers", None)
            and x.areal_mass == y.areal_mass
            and same_array(x.abd, y.abd)
            and same_array(x.thermal, y.thermal)
        )

    for key, p in a.parts.items():
        q = b.parts[key]
        if p.surface != q.surface or not same(p.wall, q.wall):
            return False
    for key, land in getattr(model, "regions", {}).items():
        reference = other.regions[key]
        if land.dimensions != reference.dimensions or not same(land.wall, reference.wall):
            return False
    return True


@dataclass(frozen=True, slots=True, eq=False, init=False)
class DesignVariable[Model]:
    """A named continuous parameter controlling a family of shell drawings.

    build(x) returns a prepared meridian or Fourier model. Construction
    prepares the nominal model and its neighbors at value ± step once.
    Use model to solve and pass the variable itself to linearize(wrt=...).
    A centered difference of fixed-displacement work and readings supplies
    the partials. The equilibrium response uses the nominal tangent.

    Keep mesh topology, feature identities, supports and angular orders
    fixed. The probe follows its part fraction and physical azimuth.
    No rounding, order selection or other discrete decisions inside build.
    Use a second step size and complete solves to verify smoothness.
    """

    name: str
    value: float
    step: float
    model: Model = field(repr=False)
    minus: Model = field(repr=False)
    plus: Model = field(repr=False)

    def __init__(self, *, name: str, value: float, step: float, build: Callable[[float], Model]):
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Give the design variable a nonempty name.")
        x = finite_number(value, name="value")
        h = positive_number(step, name="step")
        if not np.isfinite([x - h, x + h]).all() or not x - h < x < x + h:
            raise ValueError("Choose a representable finite step on both sides.")
        model = build(x)
        layout = _topology(model)
        minus, plus = build(x - h), build(x + h)
        if layout != _topology(minus) or layout != _topology(plus):
            raise ValueError(
                "Keep the mesh topology, supports, Fourier orders and feature identities fixed."
            )
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "value", x)
        object.__setattr__(self, "step", h)
        object.__setattr__(self, "model", model)
        object.__setattr__(self, "minus", minus)
        object.__setattr__(self, "plus", plus)

    @property
    def mass_gradient(self) -> float | None:
        """Change of total reference mass, including replacement lands, per unit input."""
        m0, m1, m2 = (
            getattr(m, "mass", _base(m).assembly.mass) for m in (self.model, self.minus, self.plus)
        )
        if m0 is None or m1 is None or m2 is None:
            return None
        return float((m2 - m1) / (2 * self.step))

    @property
    def volume_gradient(self) -> float:
        """Derivative of the initial enclosed volume at the pressure surface."""
        return float(
            (_base(self.plus).assembly.pressure_volume - _base(self.minus).assembly.pressure_volume)
            / (2 * self.step)
        )


type Parameter = str | DesignVariable


def bind(wrt, known, default, model):
    """Unify built-in and custom directions, retaining the requested order."""
    if wrt is None:
        wrt = tuple(default)
    elif isinstance(wrt, (str, DesignVariable)):
        wrt = (wrt,)
    names = []
    variations = {}
    for key in wrt:
        if isinstance(key, DesignVariable):
            if key.name in known:
                raise ValueError(f"Variable name {key.name!r} already exists.")
            if not _matches(model, key.model):
                raise ValueError(
                    f"The nominal drawing for {key.name!r} must match the solved model."
                )
            known[key.name] = key.value
            variations[key.name] = key
            key = key.name
        names.append(key)
    if (
        not names
        or not all(isinstance(k, str) and k in known for k in names)
        or len(set(names)) != len(names)
    ):
        raise ValueError(f"Received {names!r}. Choose distinct variables from {tuple(known)}.")
    return tuple(names), variations
