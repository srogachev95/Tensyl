"""Named scalar engineering responses for loads, design studies and derivatives."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import KW_ONLY, dataclass, replace
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.core._validation import finite_number
from tensyl.wall import Rib, Sheet, Wall
from tensyl.wall.state import MissingFeature, SectionState, von_mises

if TYPE_CHECKING:
    from tensyl.shells.drawing.lands import Region
    from tensyl.shells.results.solution import ShellState
    from tensyl.shells.solution import Solution

DISPLACEMENT = ("axial", "radial", "circumferential")
STRAIN = ("strain11", "strain22", "shear12", "curvature11", "curvature22", "twist12")
RESULTANT = ("N11", "N22", "N12", "M11", "M22", "M12")
FACE = ("sigma11", "sigma22", "tau12", "von_mises")
QUANTITIES = (*DISPLACEMENT, *STRAIN, *RESULTANT, *FACE, "axial_stress")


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

    def __post_init__(self) -> None:
        if not isinstance(self.part, str) or not self.part.strip():
            raise ValueError("Choose a nonempty part name.")
        for key in ("u", "theta"):
            object.__setattr__(self, key, finite_number(getattr(self, key), name=key))
        if not 0.0 <= self.u <= 1.0:
            raise ValueError("Probe station u must lie in [0, 1].")
        if self.side not in ("left", "right"):
            raise ValueError("Choose the left or right element at a shared node.")
        if self.region is not None and (
            not isinstance(self.region, str) or not self.region.strip()
        ):
            raise ValueError("Choose land or acreage.")
        if self.quantity not in QUANTITIES:
            raise ValueError(f"Unknown quantity {self.quantity!r}. Choose from {QUANTITIES}.")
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
            if self.quantity in FACE:
                if self.fiber not in ("inward", "outward"):
                    raise ValueError("Choose fiber='inward' or 'outward' for a skin stress.")
            elif self.fiber is not None:
                raise ValueError("Only feature stresses take a fiber.")

    def __call__(self, solution: Solution) -> float:
        """Read this quantity directly from one equilibrium."""
        state = solution.at(
            self.part, u=self.u, theta=self.theta, side=self.side, region=self.region
        )
        return float(self._read(state))

    def _read(self, state: ShellState):
        name = self.quantity
        if name in DISPLACEMENT:
            return state.displacement[..., DISPLACEMENT.index(name)]
        if name in STRAIN:
            j = STRAIN.index(name)
            return (state.strain if j < 3 else state.curvature)[..., j % 3]
        if name in RESULTANT:
            j = RESULTANT.index(name)
            return (state.membrane_force if j < 3 else state.moment)[..., j % 3]
        return self._feature(state)

    def _strip(self, wall):
        if not isinstance(wall, Wall):
            raise MissingFeature("This probe needs a wall drawing.")
        if self.quantity != "axial_stress":
            sheets = [s for s in wall.strips if isinstance(s.part, Sheet)]
            if not sheets:
                raise MissingFeature("No sheets in this wall.")
            return sheets[0 if self.fiber == "inward" else -1]
        ribs = [s for s in wall.strips if isinstance(s.part, Rib)]
        if isinstance(self.member, str):
            found = [s for s in ribs if s.part.name == self.member]
            if len(found) == 1:
                return found[0]
            raise MissingFeature(f"Choose a unique rib name or member index for {self.member!r}.")
        if self.member is None or self.member >= len(ribs):
            raise MissingFeature("This wall has no such rib member.")
        return ribs[self.member]

    def _depth(self, faces, strip):
        a, b = faces[..., strip.layer], faces[..., strip.layer + 1]
        return a if self.fiber == "inward" else b if self.fiber == "outward" else (a + b) / 2

    def _feature(self, state: SectionState):
        name = self.quantity
        assert self.fiber is not None
        if name == "axial_stress":
            strip = self._strip(state.wall)
            stress = state._stress(strip)[..., :2].sum(-1)
            if self.fiber == "centroid":
                return stress.mean(-1)
            return stress[..., int(self.fiber == "outward")]
        i = 0 if self.fiber == "inward" else -1
        stress = state.sheet_stress()[..., i, i, :]
        return von_mises(stress) if name == "von_mises" else stress[..., FACE.index(name)]


@dataclass(frozen=True, slots=True)
class Peak:
    """Signed extremum of one response on one physical part.

    Use criterion='max', 'min' or 'magnitude'. Magnitude compares absolute
    values and retains the original sign. Omit fiber to test both skin
    faces or both extreme fibers. Omit member for axial_stress to include
    all members, each with a required physical profile. All element
    limits are sampled. Ties select the first sample in member, fiber, element,
    meridian and angle order. Convergence depends on the sample spacing.
    """

    part: str
    quantity: str
    _: KW_ONLY
    criterion: Literal["magnitude", "min", "max"] = "magnitude"
    member: int | str | None = None
    fiber: Literal["inward", "outward", "centroid"] | None = None
    region: Region | None = None
    samples_per_element: int = 4
    angles: int | None = None

    def __post_init__(self) -> None:
        if self.criterion not in ("magnitude", "min", "max"):
            raise ValueError("Choose magnitude, min or max.")
        if type(self.samples_per_element) is not int or self.samples_per_element < 3:
            raise ValueError("Choose at least three samples per element.")
        if self.angles is not None and (type(self.angles) is not int or self.angles < 1):
            raise ValueError("Choose a positive number of angles.")
        self._targets()

    @property
    def _all_members(self) -> bool:
        return self.quantity == "axial_stress" and self.member is None

    def _member_fields(self, state: ShellState):
        """Member, fiber, then sample axes. Require geometry for the whole set."""
        stress = state.rib_stress()

        def read(target):
            if target.fiber == "centroid":
                return stress.mean(-1)
            return stress[..., int(target.fiber == "outward")]

        return np.stack([np.moveaxis(read(p), -1, 0) for p in self._targets()], axis=1)

    def _targets(self):
        # For a search over all members these are the per-fiber templates.
        selector = 0 if self._all_members else self.member
        faces = self.quantity in FACE or self.quantity == "axial_stress"
        fibers = ("inward", "outward") if faces and self.fiber is None else (self.fiber,)
        return tuple(
            Probe(self.part, self.quantity, u=0.0, member=selector, fiber=fiber, region=self.region)
            for fiber in fibers
        )

    def _indices(self, values: np.ndarray):
        if self.criterion == "min":
            return np.argmin(values, axis=-1)
        return np.argmax(np.abs(values) if self.criterion == "magnitude" else values, axis=-1)

    def find(self, solution: Solution) -> tuple[float, Probe]:
        """Return the signed value and its replayable fixed-station probe.

        On a zoned wall select land or acreage explicitly. Differentiate
        the resulting Probe only as a fixed-location response. A change
        of controlling station or fiber can make the peak nonsmooth.
        """
        state = solution.sample(
            self.part,
            samples_per_element=self.samples_per_element,
            angles=self.angles,
            region=self.region,
        )
        return self._locate(state)

    def refined(self, solution: Solution) -> tuple[float, Probe]:
        """Bisect the reporting intervals on the same equilibrium.

        Double the angular divisions after rounding within each material
        region. Doubling the sector count alone can leave the same five
        sample points across a narrow strip.
        """
        state = solution._sample(
            self.part, 2 * self.samples_per_element - 1, self.angles, self.region, bisect=True
        )
        return self._locate(state)

    def _locate(self, state):
        targets = self._targets()
        if self._all_members:
            values = self._member_fields(state).reshape(-1, *state.u.shape)
        else:
            values = np.stack([p._read(state) for p in targets])
        if not np.isfinite(values).all():
            raise ArithmeticError("Nonfinite samples in peak search.")
        j = int(self._indices(values.ravel()))
        f, e, i, a = np.unravel_index(j, values.shape)
        probe = replace(
            targets[f % len(targets)],
            member=int(f // len(targets)) if self._all_members else self.member,
            u=float(state.u[e, i, a]),
            theta=float(state.theta[e, i, a]),
            side="left" if i == state.u.shape[1] - 1 else "right",
        )
        return float(values.flat[j]), probe

    def __call__(self, solution: Solution) -> float:
        """Read the signed governing sample from one equilibrium."""
        return self.find(solution)[0]


def readings(probes: Mapping[str, Probe | Peak], state: Solution):
    """Evaluate mixed fixed and peak requests. Keep replayable locations for each peak."""
    values = {}
    locations = {}
    for name, target in probes.items():
        try:
            if isinstance(target, Peak):
                values[name], locations[name] = target.find(state)
            else:
                values[name] = target(state)
        except MissingFeature:
            report = getattr(state, "convergence", None)
            if not report or report.quantity(name)["reason"] != "missing":
                raise
            values[name] = None
    return values, locations
