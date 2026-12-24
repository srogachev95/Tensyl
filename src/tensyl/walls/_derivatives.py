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
        return {"thickness": wall.thickness}
    if isinstance(wall, Orthogrid):
        return dict(zip(_DIMENSIONS, _nominal(wall), strict=True))
    return {}


def derivatives(wall) -> dict[str, SectionDerivative]:
    """Differentiate the same orthogonal strip energy used in the sweep.

    Hold the skin midplane fixed. Evaluate the rational functions in the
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
        gradient = np.zeros((1, 6, 6))
        gradient[0, :3, :3] = stiffness
        gradient[0, :3, 3:] = gradient[0, 3:, :3] = wall.offset * stiffness
        gradient[0, 3:, 3:] = stiffness * (wall.thickness**2 / 4 + wall.offset**2)
        shear = np.eye(2)[None, :, :] * material.G * (5.0 / 6.0)
        mass = [material.density]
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
