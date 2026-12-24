"""Elastic section states in Tensyl's engineering-shear ordering."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Self

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core.typing import FloatArray
from tensyl.sections import BeamProfile

if TYPE_CHECKING:
    from tensyl.walls.section import PreparedSection


class MissingFeature(ValueError):
    """A valid section lacks the physical drawing needed for stress recovery."""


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
    profiles: tuple[BeamProfile | None, ...] = field(repr=False)

    def axial_stress(
        self, *, fiber: str = "centroid", member: int | str | None = None
    ) -> FloatArray:
        """Axial stress F/A + M z/Iy. Tension and z toward the outward normal are positive.

        Keep the member axis by omitting member. Use an index or unique
        label for a single member. The inward and outward fibers are the
        physical section limits, independent of the sign of eccentricity.
        """
        if fiber not in ("inward", "centroid", "outward"):
            raise ValueError("Choose fiber='inward', 'centroid' or 'outward'.")
        if member is None:
            indices = range(len(self.labels))
        elif isinstance(member, str):
            if self.labels.count(member) != 1:
                raise ValueError(f"Expected one member named {member!r}. Use a member index.")
            indices = [self.labels.index(member)]
        elif (
            isinstance(member, (int, np.integer))
            and not isinstance(member, (bool, np.bool_))
            and (0 <= member < len(self.labels))
        ):
            indices = [int(member)]
        else:
            raise IndexError("Member index outside the prepared section.")
        axial = []
        moment = []
        for i in indices:
            profile = self.profiles[i]
            if profile is None:
                raise MissingFeature(
                    f"Member {i} ({self.labels[i]!r}) needs a physical BeamProfile."
                )
            z = {"inward": profile.z_min, "centroid": 0.0, "outward": profile.z_max}[fiber]
            axial.append(1.0 / profile.area)
            moment.append(z / profile.Iy)
        if member is not None:
            i = indices[0]
            return _readonly(
                np.asarray(
                    self.axial_force[..., i] * axial[0] + self.bending_moment[..., i] * moment[0]
                )
            )
        return _readonly(self.axial_force * axial + self.bending_moment * moment)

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
class LoadSplit:
    """Section forces and moments carried by skin and individual member families.

    The final axis is N11, N22, N12, M11, M22, M12 per unit width.
    The penultimate axis of members is the original member index.
    """

    labels: tuple[str, ...]
    skin: FloatArray
    members: FloatArray

    @property
    def total(self) -> FloatArray:
        return _readonly(self.skin + self.members.sum(axis=-2))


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

    def _stress_map(self, axes: str) -> FloatArray:
        mapping = self.section._stress
        if mapping is None:
            raise MissingFeature("Skin stress requires a physical plate or laminate drawing.")
        if axes not in ("wall", "material"):
            raise ValueError("Use axes='wall' or 'material'.")
        if mapping.thermal is None and np.any(self.delta_temperature != 0):
            raise MissingFeature("Thermal stress requires known expansion in every ply.")
        return mapping.wall if axes == "wall" else mapping.material

    def _stress_at(self, matrix: FloatArray) -> FloatArray:
        eta = np.concatenate(
            (self.strain, self.curvature, self.delta_temperature[..., None]), axis=-1
        )
        return _readonly((eta @ matrix.reshape(-1, 7).T).reshape(*self.shape, *matrix.shape[:-1]))

    def skin_stress(self, *, face: str, axes: str = "wall") -> FloatArray:
        """Plane stress at the innermost or outermost physical skin face.

        Return (..., 3) in (sigma11, sigma22, tau12) order. For separated
        face sheets these are the two *external* faces of the sandwich.
        Use ply_stress to see both stresses at each interface.
        """
        if face not in ("inward", "outward"):
            raise ValueError("Specify the skin face as 'inward' or 'outward'.")
        index = 0 if face == "inward" else -1
        return self._stress_at(self._stress_map(axes)[index, index])

    def ply_stress(self, *, axes: str = "wall") -> FloatArray:
        """Classical laminate stress at every ply face, in wall or material axes.

        The result has shape (..., layer, 2, 3) ordered inward to outward,
        then inward and outward limits of each layer, then 11, 22, 12.
        It excludes local pressure bending and interlaminar stresses.
        """
        return self._stress_at(self._stress_map(axes))

    def load_split(self) -> LoadSplit:
        """Resolve the skin and rib content of all six section resultants.

        Member forces, centroid moments and torques are returned to the
        wall basis by virtual work, accounting for offsets, orientations,
        length density and multiplicity. The skin is the remaining load.
        """
        ribs = self.recover()
        transform = self.section._projection
        if transform is None:
            raise ValueError("A member load split requires a stiffened section.")
        members = _readonly(np.einsum("...ij,ijk->...ik", ribs._values, transform))
        total = np.concatenate((self.membrane_force, self.moment), axis=-1)
        return LoadSplit(ribs.labels, _readonly(total - members.sum(axis=-2)), members)

    def recover(self) -> MemberResponse:
        """Recover the affine beam loads for each member of the original cell.

        Uses Nemeth's first approximation with zero transverse shear strain.
        The skin datum, member axes, offsets and uniform thermal expansion
        are the same ones used to form the section.
        """
        return self.section._recover(self)


def principal_stresses(stress: ArrayLike) -> FloatArray:
    """In-plane principal stresses, largest first, from (..., 3) in 11, 22, 12 order.

    Eigenvalues of the symmetric plane stress tensor. Tension is positive.
    The out-of-plane zero is excluded. The result ends in a pair.
    """
    x, y, xy = np.moveaxis(_components(stress, "stress"), -1, 0)
    center = 0.5 * x + 0.5 * y
    radius = np.hypot(0.5 * x - 0.5 * y, xy)
    return _readonly(np.stack((center + radius, center - radius), axis=-1))


def von_mises(stress: ArrayLike) -> FloatArray:
    """Plane stress von Mises equivalent stress from (..., 3) in 11, 22, 12 order.

    Square root of three times the second deviatoric invariant with zero
    through-thickness stress and shear. Use for isotropic material screening.
    """
    x, y, xy = np.moveaxis(_components(stress, "stress"), -1, 0)
    return _readonly(
        np.asarray(np.hypot(0.5 * x + 0.5 * y, np.sqrt(3.0) * np.hypot(0.5 * x - 0.5 * y, xy)))
    )
