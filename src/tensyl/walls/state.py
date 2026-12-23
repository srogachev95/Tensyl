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
    axial_force: FloatArray
    bending_moment: FloatArray
    transverse_shear_force: FloatArray
    in_plane_shear_force: FloatArray | None = None
    torque: FloatArray | None = None


@dataclass(frozen=True, slots=True, eq=False)
class PlateStress:
    """Physical plate coordinates, area weights and plane stress at Gauss points.

    The final two stress axes are station and (aa, bb, ab). The preceding
    axes match the requested section states. Use weights for area integrals.
    """

    plate: str
    offset: float
    a: FloatArray = field(repr=False)
    b: FloatArray = field(repr=False)
    weights: FloatArray = field(repr=False)
    stress: FloatArray = field(repr=False)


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
    bay_pressure: FloatArray = field(repr=False)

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
            bay_pressure=_readonly(np.asarray(self.bay_pressure[index])),
            **self._select(index, vector),
        )

    @property
    def bay_deflection(self) -> FloatArray:
        """Work-conjugate mean outward displacement of the skin relative
        to the grid after subtracting the smooth shell deformation."""
        cell = self.section._periodic
        if cell is None or cell.pressure_resultants is None or cell.compliance is None:
            raise ValueError("Prepare the periodic section with stringer_pressure_share.")
        value = self._mechanical()[..., :6] @ cell.pressure_resultants
        return _readonly(np.asarray(value + self.bay_pressure * cell.compliance))

    def strain_at(self, z: ArrayLike) -> FloatArray:
        """Return total in-plane strain at signed distance z along +n.

        z broadcasts with the leading state axes. This kinematic value
        also exists at empty points of the smeared section.
        """
        return _readonly(self.strain + _real(z, "z")[..., None] * self.curvature)

    def skin_stress(self, *, face: str) -> FloatArray:
        """Area-average plane stress at the inward or outward skin face.

        The result uses (sigma11, sigma22, tau12). Subtract free expansion
        before applying the isotropic plane-stress law. Use plate_stress to resolve
        local pressure bending within a pocket.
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

    def _mechanical(self) -> FloatArray:
        wall = self.section.wall
        eta = np.concatenate([self.strain, self.curvature], axis=-1)
        if isinstance(wall, (Skin, Orthogrid)) and wall.material.alpha is not None:
            eta[..., :2] -= (wall.material.alpha * self.delta_temperature)[..., None]
        if self.section.pressure_resultants is not None:
            return np.concatenate([eta, self.bay_pressure[..., None]], axis=-1)
        return eta

    def plate_stress(self, plate: str, *, offset: float = 0.0) -> PlateStress:
        """Local plane stress at a signed offset from a plate midsurface.

        For the skin, a and b run along axes 1 and 2 and the offset is
        positive outward. For a web, a follows the rib and b measures depth
        into the rib from the skin midplane. The stringer offset is positive
        along 2 and the ring offset along 1. Requires a periodic section.
        """
        cell = self.section._periodic
        if cell is None:
            raise ValueError("Local plate stresses require model='periodic'.")
        labels = ("skin", "stringer", "ring")
        if plate not in labels:
            raise ValueError("Choose 'skin', 'stringer' or 'ring'.")
        i = labels.index(plate)
        patch = cell.plates[i]
        z = _real(offset, "offset")
        if z.ndim:
            raise ValueError("Use one offset for all requested states.")
        factor = cell.side if i == 0 else 1
        operator = patch.stress(cell.recovery[cell.sl[i]], factor * float(z) / cell.scale)
        stress = self._mechanical() @ operator.reshape(-1, cell.recovery.shape[1]).T
        stress = (
            stress.reshape(*self.strain.shape[:-1], 3, patch.weight.size) * cell.wall.material.E
        )
        return PlateStress(
            plate,
            float(z),
            _readonly(patch.xy[0] * cell.scale),
            _readonly(patch.xy[1] * cell.scale),
            _readonly(patch.weight * cell.scale**2),
            _readonly(stress.swapaxes(-1, -2)),
        )

    def recover(self) -> MemberResponse:
        """Recover member loads about each rib centroid.

        Analytical cells use Nemeth's first approximation at zero transverse
        shear strain. The periodic orthogrid integrates the web stresses
        along each rib. Beam torque and in-plane shear are unavailable there.
        """
        return self.section._recover(self)
