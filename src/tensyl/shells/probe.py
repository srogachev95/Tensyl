"""Named scalar engineering responses for loads, design studies and derivatives."""

from __future__ import annotations

from dataclasses import KW_ONLY, dataclass
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.core._validation import finite_number
from tensyl.walls.state import SectionState, von_mises

if TYPE_CHECKING:
    from tensyl.shells.coupled import HarmonicSolution
    from tensyl.shells.lands import Region
    from tensyl.shells.solution import ShellState, Solution

_DISPLACEMENT = ("axial", "radial", "circumferential")
_STRAIN = ("strain11", "strain22", "shear12", "curvature11", "curvature22", "twist12")
_RESULTANT = ("N11", "N22", "N12", "M11", "M22", "M12")
_FACE = ("sigma11", "sigma22", "tau12", "von_mises")
_QUANTITIES = (*_DISPLACEMENT, *_STRAIN, *_RESULTANT, *_FACE, "axial_stress")


@dataclass(frozen=True, slots=True)
class Probe:
    """One scalar at a physical station. Call the probe on any matching solution.

    u is the fraction of the part parameter and theta is in radians.
    The wall axes are meridian and negative azimuth. Specify fiber for
    skin stresses. For rib axial_stress supply member and fiber.
    """

    part: str
    quantity: str
    _: KW_ONLY
    u: float
    theta: float = 0.0
    side: Literal["left", "right"] = "right"
    fiber: Literal["inward", "outward", "centroid"] | None = None
    member: int | str | None = None
    region: Region | None = None

    def __post_init__(self):
        if not isinstance(self.part, str) or not self.part.strip():
            raise ValueError("Choose a nonempty part name.")
        for key in ("u", "theta"):
            object.__setattr__(self, key, finite_number(getattr(self, key), name=key))
        if not 0.0 <= self.u <= 1.0:
            raise ValueError("Probe station u must lie in [0, 1].")
        if self.side not in ("left", "right"):
            raise ValueError("Choose the left or right element at a shared node.")
        if self.region not in (None, "land", "acreage"):
            raise ValueError("Choose land or acreage.")
        if self.quantity not in _QUANTITIES:
            raise ValueError(f"Unknown quantity {self.quantity!r}. Choose from {_QUANTITIES}.")
        if self.quantity == "axial_stress":
            if self.member is None or self.fiber not in ("inward", "outward", "centroid"):
                raise ValueError("Supply member and fiber for axial_stress.")
            if not (
                isinstance(self.member, str)
                and self.member.strip()
                or isinstance(self.member, (int, np.integer))
                and not isinstance(self.member, (bool, np.bool_))
                and self.member >= 0
            ):
                raise ValueError("Use a nonnegative member index or a unique member label.")
        else:
            if self.member is not None:
                raise ValueError("Only axial_stress takes a member.")
            if self.quantity in _FACE:
                if self.fiber not in ("inward", "outward"):
                    raise ValueError("Choose fiber='inward' or 'outward' for a skin stress.")
            elif self.fiber is not None:
                raise ValueError("Only feature stresses take a fiber.")

    def __call__(self, solution: Solution | HarmonicSolution) -> float:
        """Read this quantity directly from one equilibrium."""
        state = solution.at(
            self.part, u=self.u, theta=self.theta, side=self.side, region=self.region
        )
        return float(self._read(state))

    def _read(self, state: ShellState):
        name = self.quantity
        if name in _DISPLACEMENT:
            return state.displacement[..., _DISPLACEMENT.index(name)]
        if name in _STRAIN:
            j = _STRAIN.index(name)
            return (state.strain if j < 3 else state.curvature)[..., j % 3]
        if name in _RESULTANT:
            j = _RESULTANT.index(name)
            return (state.membrane_force if j < 3 else state.moment)[..., j % 3]
        return self._feature(state)

    def _feature(self, state: SectionState):
        name = self.quantity
        assert self.fiber is not None
        if name == "axial_stress":
            return state.recover().axial_stress(fiber=self.fiber, member=self.member)
        stress = state.skin_stress(face=self.fiber)
        return von_mises(stress) if name == "von_mises" else stress[..., _FACE.index(name)]
