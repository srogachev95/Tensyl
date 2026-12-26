"""Recover forces and stresses in the material that carries them."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, NamedTuple, Self

import numpy as np

from .layers import Rib, Sheet

if TYPE_CHECKING:
    from .section import Section


class MissingFeature(ValueError):
    """A valid section lacks the physical drawing needed for stress recovery."""


def _real(values: object, name: str) -> np.ndarray:
    raw = np.asarray(values)
    if raw.dtype.kind not in "iuf":
        raise ValueError(f"{name} must contain real numbers.")
    result = np.asarray(raw, dtype=np.float64)
    if not np.isfinite(result).all():
        raise ValueError(f"{name} must be finite.")
    return result


def _components(values: object, name: str) -> np.ndarray:
    result = _real(values, name)
    if result.shape[-1:] != (3,):
        raise ValueError(f"{name} needs (..., 3) in 11, 22, 12 order, got {result.shape}.")
    return result


def _readonly(values: np.ndarray) -> np.ndarray:
    if not np.isfinite(values).all():
        raise ArithmeticError("Section calculation produced a non-finite result.")
    values.setflags(write=False)
    return values


def principal_stresses(stress: object) -> np.ndarray:
    """In-plane principal stresses, largest first, from (..., 3) in 11, 22, 12 order.

    Eigenvalues of the symmetric plane stress tensor. Tension is positive.
    The out-of-plane zero is excluded. The result ends in a pair.
    """
    x, y, xy = np.moveaxis(_components(stress, "stress"), -1, 0)
    center = 0.5 * x + 0.5 * y
    radius = np.hypot(0.5 * x - 0.5 * y, xy)
    return _readonly(np.stack((center + radius, center - radius), axis=-1))


def von_mises(stress: object) -> np.ndarray:
    """Plane stress von Mises equivalent stress from (..., 3) in 11, 22, 12 order.

    Square root of three times the second deviatoric invariant with zero
    through-thickness stress and shear. Use for isotropic material screening.
    """
    x, y, xy = np.moveaxis(_components(stress, "stress"), -1, 0)
    return _readonly(
        np.asarray(np.hypot(0.5 * x + 0.5 * y, np.sqrt(3.0) * np.hypot(0.5 * x - 0.5 * y, xy)))
    )


class RibForces(NamedTuple):
    """Line load integrated across a single rib, with moment about its own center."""

    axial: np.ndarray
    moment: np.ndarray
    torque: np.ndarray


@dataclass(frozen=True, slots=True, eq=False)
class SectionState:
    """Total strain and curvature with mechanical forces and moments per unit width."""

    wall: Section = field(repr=False)
    strain: np.ndarray
    curvature: np.ndarray
    membrane_force: np.ndarray
    moment: np.ndarray
    delta_temperature: np.ndarray = field(repr=False)

    @property
    def shape(self):
        return self.strain.shape[:-1]

    def _select(self, index, vector):
        return {}

    def __getitem__(self, index) -> Self:
        if self.wall.shape:
            raise ValueError("Select designs with wall.take before indexing load cases.")
        vector = (index if isinstance(index, tuple) else (index,)) + (slice(None),)
        return replace(
            self,
            strain=_readonly(self.strain[vector]),
            curvature=_readonly(self.curvature[vector]),
            membrane_force=_readonly(self.membrane_force[vector]),
            moment=_readonly(self.moment[vector]),
            delta_temperature=_readonly(np.asarray(self.delta_temperature[index])),
            **self._select(index, vector),
        )

    def strain_at(self, z):
        """Total strain at depth z, positive outward from the datum."""
        return self.strain + _real(z, "z")[..., None] * self.curvature

    def _strips(self, kind=None):
        strips = getattr(self.wall, "strips", None)
        if strips is None:
            raise MissingFeature("Stress recovery needs a wall drawing.")
        return [s for s in strips if kind is None or isinstance(s.part, kind)]

    def _depth(self, value):
        return np.broadcast_to(value, self.wall.shape).reshape(
            self.wall.shape + (1,) * (len(self.shape) - len(self.wall.shape))
        )

    def _stress(self, s):
        z = np.stack([self._depth(s.lo), self._depth(s.hi)], axis=-1)
        eps = self.strain[..., None, :] + z[..., None] * self.curvature[..., None, :]
        if s.alpha is not None:
            eps = eps - self.delta_temperature[..., None, None] * s.alpha
        return eps @ s.law.T

    def sheet_stress(self, *, axes="wall"):
        """Inner and outer face stresses in each sheet, in 11, 22, 12 order."""
        if axes not in ("wall", "material"):
            raise ValueError("Choose wall or material axes.")
        rows = []
        for s in self._strips(Sheet):
            stress = self._stress(s)
            if axes == "material":
                c, d = np.cos(s.part.angle), np.sin(s.part.angle)
                stress = stress @ np.array(
                    [
                        [c * c, d * d, -c * d],
                        [d * d, c * c, c * d],
                        [2 * c * d, -2 * c * d, c * c - d * d],
                    ]
                )
            rows.append(stress)
        if not rows:
            raise MissingFeature("The wall has no sheets.")
        return np.stack(rows, axis=-3)

    def rib_stress(self):
        """Axial stresses at the inner and outer edges of each rib strip."""
        rows = [self._stress(s)[..., :2].sum(-1) for s in self._strips(Rib)]
        if not rows:
            raise MissingFeature("The wall has no ribs.")
        return np.stack(rows, axis=-2)

    def rib_forces(self):
        """Axial force, bending moment and torque per rib."""
        stress = self.rib_stress()
        rows = []
        for i, s in enumerate(self._strips(Rib)):
            a, b = stress[..., i, 0], stress[..., i, 1]
            h = self._depth(s.hi - s.lo)
            area = h * self._depth(s.part.width)
            GJ = self._depth(s.torsion * s.part.pitch)
            rows.append(
                ((a + b) * area / 2, (b - a) * area * h / 12, GJ * (self.curvature @ s.twist))
            )
        return RibForces(*(np.stack(column, axis=-1) for column in zip(*rows, strict=True)))

    def load_split(self):
        """Force and moment per unit wall width in each strip, including rib twist."""
        rows = []
        for s in self._strips():
            a, b = np.moveaxis(self._stress(s), -2, 0)
            h = self._depth(s.hi - s.lo)[..., None]
            area = h * self._depth(s.share)[..., None]
            N = area * (a + b) / 2
            M = N * self._depth(s.hi + s.lo)[..., None] / 2 + area * h * (b - a) / 12
            if s.twist is not None:
                M = M + (self._depth(s.torsion) * (self.curvature @ s.twist))[..., None] * s.twist
            rows.append(np.concatenate((N, M), axis=-1))
        return np.stack(rows, axis=-2)
