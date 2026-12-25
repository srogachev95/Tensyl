"""Partial derivatives of the section energy at a fixed physical datum."""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from tensyl.core.typing import FloatArray
from tensyl.walls.drawing import Orthogrid, Skin
from tensyl.walls.state import _readonly
from tensyl.walls.sweep import _DIMENSIONS, _METRICS, _matrix, _metrics, _nominal


class SectionDerivative(NamedTuple):
    """First derivatives with respect to one continuous drawing dimension.

    thermal is the six-component thermal resultant derivative per unit
    temperature change. Missing mass or expansion data stay unknown.
    """

    abd: FloatArray
    As: FloatArray
    areal_mass: float | None
    thermal: FloatArray | None


def dimensions(wall) -> dict[str, float]:
    if isinstance(wall, Skin):
        if isinstance(wall.material, tuple):
            return {}
        return {"thickness": wall.thickness, "offset": wall.offset}
    if isinstance(wall, Orthogrid):
        return dict(zip(_DIMENSIONS, _nominal(wall), strict=True))
    return {}


def derivatives(wall) -> dict[str, SectionDerivative]:
    """Differentiate the same orthogonal strip energy used in the sweep.

    Hold the shell datum fixed. A sheet with signed offset z contributes
    B=zA and D=(z²+t²/12)A by direct integration of plane stress.
    Evaluate the rational functions in the
    interior of the drawing domain. Simultaneous complex steps give one
    direction per row with no subtraction. See Squire and Trapp (1998),
    SIAM Review 40, pp. 110-112, doi:10.1137/S003614459631241X.
    """
    dims = dimensions(wall)
    if not dims:
        raise ValueError("Section derivatives require a Skin or Orthogrid drawing.")
    material = wall.material
    count = len(dims)
    if isinstance(wall, Skin):
        stiffness = material.plane_stress_stiffness()
        gradient = np.zeros((count, 6, 6))
        gradient[0, :3, :3] = stiffness
        gradient[0, :3, 3:] = gradient[0, 3:, :3] = wall.offset * stiffness
        gradient[0, 3:, 3:] = stiffness * (wall.thickness**2 / 4 + wall.offset**2)
        gradient[1, :3, 3:] = gradient[1, 3:, :3] = wall.thickness * stiffness
        gradient[1, 3:, 3:] = 2 * wall.offset * wall.thickness * stiffness
        shear = np.zeros((count, 2, 2))
        shear[0] = np.eye(2) * material.G * (5.0 / 6.0)
        mass = [material.density, 0.0 if material.density is not None else None]
    else:
        step = 1.0e-24
        values = np.array(list(dims.values())) + 1j * step * np.eye(count)
        data = _metrics(wall, tuple(values.T), _METRICS)
        data["valid"] = np.ones(count, bool)
        gradient = _matrix(data).imag / step
        shear = np.zeros((count, 2, 2))
        shear[:, 0, 0] = data["As11"].imag / step
        shear[:, 1, 1] = data["As22"].imag / step
        mass = (
            [None] * count
            if material.density is None
            else (data["areal_mass"].imag / step).tolist()
        )
    return {
        key: SectionDerivative(
            _readonly(K),
            _readonly(S),
            m,
            None if material.alpha is None else _readonly(material.alpha * (K[:, 0] + K[:, 1])),
        )
        for key, K, S, m in zip(dims, gradient, shear, mass, strict=True)
    }
