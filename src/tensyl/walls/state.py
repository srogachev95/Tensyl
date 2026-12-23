"""Elastic section states in Tensyl's engineering-shear ordering."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Self

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core.typing import FloatArray
from tensyl.walls.drawing import Orthogrid, Skin

if TYPE_CHECKING:
    from tensyl.walls.section import PreparedSection


def _real(values: ArrayLike, name: str) -> FloatArray:
    raw = np.asarray(values)
    if raw.dtype.kind not in "iuf":
        raise ValueError(f"{name} must contain real numbers.")
    result = np.asarray(raw, dtype=np.float64)
    if not np.isfinite(result).all():
        raise ValueError(f"{name} must be finite.")
    return result


def _components(values: ArrayLike, name: str) -> FloatArray:
    result = _real(values, name)
    if result.shape[-1:] != (3,):
        raise ValueError(f"{name} needs (..., 3) in 11, 22, 12 order, got {result.shape}.")
    return result


def _readonly(values: FloatArray) -> FloatArray:
    if not np.isfinite(values).all():
        raise ArithmeticError("Section calculation produced a non-finite result.")
    values.setflags(write=False)
    return values


@dataclass(frozen=True, slots=True, eq=False)
class MemberResponse:
    """Per-member resultants with the final axis in cell order.

    Use labels for display. The index identifies the member even when
    two blades share a label. Compression is negative. The bending moment
    is about the member centroid. Torque is conjugate to -kappa12/2.
    """

    labels: tuple[str, ...]
    _values: FloatArray = field(repr=False)

    @property
    def axial_force(self) -> FloatArray:
        return self._values[..., 0]

    @property
    def in_plane_shear_force(self) -> FloatArray:
        return self._values[..., 1]

    @property
    def transverse_shear_force(self) -> FloatArray:
        return self._values[..., 2]

    @property
    def bending_moment(self) -> FloatArray:
        return self._values[..., 3]

    @property
    def torque(self) -> FloatArray:
        return self._values[..., 4]


@dataclass(frozen=True, slots=True, eq=False)
class SectionState:
    """Midplane response about the prepared datum, ending in (11, 22, 12).

    Strain and curvature include free thermal expansion. Membrane force
    and moment are mechanical resultants per unit width. Positive curvature
    stretches fibers on the positive side of the reference.
    """

    section: PreparedSection = field(repr=False)
    strain: FloatArray
    curvature: FloatArray
    membrane_force: FloatArray
    moment: FloatArray
    delta_temperature: FloatArray = field(repr=False)

    @property
    def shape(self) -> tuple[int, ...]:
        """Broadcast shape of cases and stations, excluding the three components."""
        return self.strain.shape[:-1]

    def _select(self, index, vector):
        return {}

    def __getitem__(self, index) -> Self:
        """Index case and station axes together, preserving the section and all components."""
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

    def strain_at(self, z: ArrayLike) -> FloatArray:
        """Return total in-plane strain at signed distance z along +n.

        z broadcasts with the leading state axes. This kinematic value
        also exists at empty points of the smeared section.
        """
        return _readonly(self.strain + _real(z, "z")[..., None] * self.curvature)

    def skin_stress(self, *, face: str) -> FloatArray:
        """Affine plane stress at the inward or outward skin face.

        The result uses (sigma11, sigma22, tau12). Subtract free expansion
        before applying the isotropic plane-stress law. Pressure bending
        within a pocket is outside this section approximation.
        """
        wall = self.section.wall
        if not isinstance(wall, (Skin, Orthogrid)):
            raise ValueError("Skin stress requires a physical Skin or Orthogrid drawing.")
        if face not in ("inward", "outward"):
            raise ValueError("Specify the skin face as 'inward' or 'outward'.")
        t = wall.thickness if isinstance(wall, Skin) else wall.skin_thickness
        strain = self.strain_at((0.5 if face == "outward" else -0.5) * t).copy()
        if wall.material.alpha is not None:
            strain[..., :2] -= (wall.material.alpha * self.delta_temperature)[..., None]
        return _readonly(strain @ wall.material.plane_stress_stiffness().T)

    def recover(self) -> MemberResponse:
        """Recover the affine beam loads for each member of the original cell.

        Uses Nemeth's first approximation with zero transverse shear strain.
        The skin datum, member axes, offsets and uniform thermal expansion
        are the same ones used to form the section.
        """
        return self.section._recover(self)
