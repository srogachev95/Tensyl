"""Recover section strains at actual stations from converged displacements."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Literal

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core.typing import FloatArray
from tensyl.shells.drawing.loads import Case
from tensyl.shells.element._mesh import interpolate
from tensyl.shells.element.kinematics import measures
from tensyl.shells.results.sampling import FieldQueries, _pressure
from tensyl.walls.state import SectionState, _readonly, _real

if TYPE_CHECKING:
    from tensyl.shells.analysis.equilibrium import PreparedAssembly
    from tensyl.shells.analysis.stability import StabilityCheck
    from tensyl.shells.drawing.lands import Region
    from tensyl.shells.drawing.loads import Joint, RingReaction


@dataclass(frozen=True, slots=True, eq=False)
class ShellState(SectionState):
    """A section state on the reference shell, plus its position and displacement.

    pressure is the signed field on the physical pressure face, at the current
    position for nonlinear geometry and the reference position for linear.
    x and radius always locate the original analysis datum.
    """

    part: str
    u: FloatArray
    x: FloatArray
    radius: FloatArray
    displacement: FloatArray
    theta: FloatArray
    pressure: FloatArray
    region: Region | None = None

    def _select(self, index, vector):
        return {
            "u": _readonly(np.asarray(self.u[index])),
            "theta": _readonly(np.asarray(self.theta[index])),
            "pressure": _readonly(np.asarray(self.pressure[index])),
            "x": _readonly(np.asarray(self.x[index])),
            "radius": _readonly(np.asarray(self.radius[index])),
            "displacement": _readonly(self.displacement[vector]),
        }

    @property
    def axial(self) -> FloatArray:
        """Displacement along the assembly axis."""
        return self.displacement[..., 0]

    @property
    def radial(self) -> FloatArray:
        """Displacement away from the axis, not generally along the shell normal."""
        return self.displacement[..., 1]

    @property
    def circumferential(self) -> FloatArray:
        """Displacement in the direction of increasing azimuth."""
        return self.displacement[..., 2]


def _strain(value, ref, linear):
    result = np.empty((len(ref), 6))
    pole = ref[:, 0] == 0
    regular = value[~pole]
    field = np.concatenate((regular, np.zeros_like(regular)), axis=-2)
    if linear:
        # Directional derivative at zero. All operations in measures are
        # analytic near the reference, so complex step avoids cancellation
        # and a second implementation of the linear shell equations.
        result[~pole] = measures(1.0e-24j * field, ref[~pole])[0].imag / 1.0e-24
    else:
        result[~pole] = measures(field, ref[~pole])[0]
    if pole.any():
        # Smooth order zero has equal radial and hoop stretches at a pole.
        du = value[pole, 1, :]
        tr = ref[pole, 2]
        e = tr * du[:, 1]
        if not linear:
            e += 0.5 * np.sum(du * du, axis=-1)
        k = tr * value[pole, 2, 0]
        result[pole] = np.stack((e, e, 0.0 * e, k, k, 0.0 * k), axis=1)
    return result


def station(model, part, *, u, side):
    """Locate samples on the chosen side of an element or assembly joint."""
    if side not in ("left", "right"):
        raise ValueError("Select the 'left' or 'right' element at a mesh node.")
    coords = _real(u, "u").copy()
    positions = model.assembly.at(part, u=coords)
    shell = model.assembly.parts[part]
    nodes = shell.stations
    t = coords.ravel()
    # Snap only arithmetic roundoff at a mesh node, before choosing a side.
    nearest = np.searchsorted(nodes, t)
    for j in (nearest, nearest - 1):
        t = np.where(abs(t - nodes[j]) <= 8 * np.finfo(float).eps, nodes[j], t)
    i = np.clip(np.searchsorted(nodes, t, side=side) - 1, 0, shell.elements - 1)
    local = (t - nodes[i]) / (nodes[i + 1] - nodes[i])
    ref, shape, _ = interpolate(shell, i, local[:, None])
    m = model._mesh
    return coords, positions, shell, ref, shape, m.spans[part].start + i


@dataclass(frozen=True, slots=True, eq=False)
class Solution(FieldQueries):
    """One equilibrated case. The reported tangent check covers order zero only."""

    model: PreparedAssembly = field(repr=False)
    case: Case
    geometry: Literal["linear", "nonlinear"]
    iterations: int
    residual: float
    correction: float
    positive_definite: bool
    reactions: FloatArray
    support_reactions: Mapping[Joint, RingReaction] = field(repr=False)
    _q: FloatArray = field(repr=False)
    _tangent: FloatArray = field(repr=False)

    @property
    def displacements(self) -> FloatArray:
        """Node by component array in axial, radial, positive azimuthal order."""
        return _readonly(self._q[self.model._mesh.translations])

    def _local(self):
        mesh = self.model._mesh
        raw = self._q[mesh.indices]
        if mesh.joints and self.geometry == "nonlinear":
            return mesh.joints.axis(raw).local
        return raw

    def at(
        self,
        part: str,
        *,
        u: ArrayLike,
        theta: ArrayLike = 0.0,
        side: Literal["left", "right"] = "right",
        region: Region | None = None,
    ) -> ShellState:
        """Evaluate the solution at part fractions u, retaining the supplied shape.

        The response is independent of theta in radians. Supply angles
        for replay with the same query as a harmonic solution. Their shape
        broadcasts with u. Choose a part to select the side of a joint. Within a part, curvature
        can have two values at an element boundary. Pick the left or right
        element. At the two ends only the incident element is used.
        """
        if region is not None:
            raise ValueError("Choose a region only on a part with longitudinal lands.")
        coordinates, angles = np.broadcast_arrays(_real(u, "u"), _real(theta, "theta"))
        coords, positions, shell, ref, shape, elements = station(
            self.model, part, u=coordinates, side=side
        )
        q = self._local()[elements]
        value = np.einsum("aijk,ak->aij", shape[:, 0], q)
        eta = _strain(value, ref[:, 0], self.geometry == "linear").reshape(coords.shape + (6,))
        state = shell.section.evaluate(
            strain=eta[..., :3],
            curvature=eta[..., 3:],
            delta_temperature=self.case.delta_temperature,
        )
        return ShellState(
            state.section,
            state.strain,
            state.curvature,
            state.membrane_force,
            state.moment,
            state.delta_temperature,
            part,
            _readonly(coords),
            _readonly(np.asarray(positions.x)),
            _readonly(np.asarray(positions.radius)),
            _readonly(value[:, 0, :].reshape(coords.shape + (3,))),
            _readonly(angles.copy()),
            _readonly(
                _pressure(self, np.ravel(positions.x), ref[:, 0], value).reshape(coords.shape)
            ),
        )

    def stability(self, *, orders: Iterable[int] | None = None, accuracy=None) -> StabilityCheck:
        """Check the updated tangent at selected nonnegative circumferential orders."""
        from tensyl.shells.analysis.accuracy import limits
        from tensyl.shells.analysis.stability import StabilityCheck
        from tensyl.shells.system._fourier import FourierTangent, orders_tuple

        scan = orders_tuple(range(limits(accuracy).max_order + 1) if orders is None else orders)
        return StabilityCheck(scan, FourierTangent(self).unstable(scan))
