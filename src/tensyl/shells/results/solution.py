"""Recover section strains at actual stations from converged displacements."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from tensyl.core.typing import FloatArray
from tensyl.shells.element.kinematics import measures
from tensyl.shells.element.mesh import interpolate
from tensyl.walls.state import SectionState, _readonly, _real

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

    from tensyl.shells.drawing.lands import Region
    from tensyl.shells.model import Model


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


def axis_strain(value: np.ndarray, ref: np.ndarray, linear: bool) -> np.ndarray:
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


def station(model: Model, part: str, *, u: ArrayLike, side: str):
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
