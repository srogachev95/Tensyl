"""Classical laminate recovery at both limits of each physical layer."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from tensyl.core.constitutive import ABDStiffness
from tensyl.core.rotations import resultant_transform
from tensyl.core.typing import FloatArray
from tensyl.materials.laminates import PlateLayer, _transformed_q
from tensyl.materials.thermal import _ply_expansion
from tensyl.walls.state import _readonly


@dataclass(frozen=True, slots=True, eq=False)
class LayerMap:
    layers: tuple[PlateLayer, ...]
    wall: FloatArray
    material: FloatArray
    thermal: FloatArray | None


def layer_map(skin: ABDStiffness) -> LayerMap | None:
    """Integrate each affine stress operator against 1 and z as a preparation check."""
    if not skin.layers:
        return None
    wall = np.zeros((len(skin.layers), 2, 3, 7))
    local = np.empty_like(wall)
    combined = np.zeros((6, 7))
    has_expansion = True
    layers = []
    for i, layer in enumerate(skin.layers):
        if not isinstance(layer, PlateLayer):
            raise TypeError("Physical skin recovery needs a PlateLayer at each position.")
        layers.append(layer)
        ply = layer.ply
        Q = _transformed_q(ply.material, ply.angle_rad)
        t = ply.thickness
        a, b = layer.inward, layer.outward
        wall[i, :, :, :3] = Q
        wall[i, 0, :, 3:6] = a * Q
        wall[i, 1, :, 3:6] = b * Q
        alpha = _ply_expansion(ply)
        if alpha is None:
            has_expansion = False
        else:
            wall[i, :, :, 6] = -(Q @ alpha)
        local[i] = resultant_transform(ply.angle_rad) @ wall[i]
        # Evaluate integrals using exact endpoint weights for a linear stress.
        left, right = wall[i]
        combined[:3] += (t / 2) * (left + right)
        combined[3:] += (t / 6) * ((2 * a + b) * left + (a + 2 * b) * right)
    # A supplied or replaced matrix cannot keep a stale recovery drawing.
    # Use block scales so a zero in B allows cancellation at roundoff.
    C = skin.C8[:6, :6]
    A = np.max(np.abs(C[:3, :3]))
    D = np.max(np.abs(C[3:, 3:]))
    scales = np.repeat(np.sqrt([A, D]), 3)
    if not np.all(np.abs(C - combined[:, :6]) <= 1e-10 * np.outer(scales, scales)):
        raise ValueError("Plate layers do not reproduce the supplied A, B and D about this datum.")
    return LayerMap(
        tuple(layers),
        _readonly(wall),
        _readonly(local),
        _readonly(-combined[:, 6]) if has_expansion else None,
    )
