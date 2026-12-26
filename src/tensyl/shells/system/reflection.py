"""Reflection in the plane through the middle of a repeated cylindrical strip.

For a paired phase let C advance one sector and alpha be its phase angle.
J = (C - cos(alpha) I) / sin(alpha) commutes with both pencil matrices
and exchanges the two reflection parities. Each real mode in one parity
therefore has an independent partner in the other. Periodic and alternating
phases have no such map. Always keep both parities there.
"""

from dataclasses import dataclass

import numpy as np


def _symmetric(abd):
    # Reflection changes the sign of the two engineering shear entries.
    # A 90-degree rib can leave a roundoff-size coupling.
    scale = np.sqrt(np.diag(abd))
    cross = np.ix_([0, 1, 3, 4], [2, 5])
    return bool(np.all(abs(abd[cross]) <= 1e-14 * np.outer(scale, scale)[cross]))


def _mirrored(intervals):
    for patch in intervals:
        kind = patch.owner.rsplit(":", 1)[-1]
        other = {"stock": "stock", "left": "right", "right": "left"}[kind]
        cells = {(level, 2**level - i - 1) for level, i in patch.cells}
        if not any(p.owner.endswith(":" + other) and set(p.cells) == cells for p in intervals):
            return False
    return True


def axis(model, case, loads=()):
    """Return a reflection axis only for the admitted linear preload and trial space."""
    if not model.space.released or not model.enrichment.reflect or model.repeats < 3:
        return None
    if loads or case.loads or model.pattern_loads or len(model.regions) != 1:
        return None
    if case.pressure or case.pressure_gradient or case.delta_temperature or case.stage_inputs:
        return None
    (((part, _), land),) = model.regions.items()
    if land.count != model.repeats or not _mirrored(model.space.intervals):
        return None
    panel = model.base.assembly.parts[part].wall
    if not (_symmetric(panel.abd) and _symmetric(land.wall.abd)):
        return None
    return land.angle


def check_preload(zero, angle):
    """Reject symmetry breaking in the actual displacement, slope and curvature."""
    space = zero.space
    q = zero.local.reshape(-1, space.width)
    signs = np.tile([1, 1, 1, 1, -1, -1], len(q) // 6)
    reflected = space.at(2 * angle - space.theta)
    for j in range(3):
        a = space.phi[:, j] @ q.T
        b = reflected[:, j] @ q.T * ((-1) ** j * signs)
        if np.linalg.norm(a - b) > 1e-7 * np.linalg.norm(a):
            raise ArithmeticError("The preload breaks reflection symmetry.")


def _columns(space, angle):
    """Separate scalar parities within the harmonics, smooth columns and releases."""
    # Evaluate the involution by reversing the ordered rule. Re-evaluating
    # the same point a few ulps away amplifies cancellation in narrow lands.
    theta = space.theta
    first = np.argmin(abs(np.sin((theta + theta[0] - 2 * angle) / 2)))
    index = (first - np.arange(len(theta))) % len(theta)
    if np.max(abs(np.sin((theta[index] + theta - 2 * angle) / 2))) > 1e-12 or not np.allclose(
        space.weights, space.weights[index], rtol=1e-11, atol=0
    ):
        raise ArithmeticError("Reflection requires a symmetric quadrature.")
    weight = np.sqrt(space.weights[:, None])
    w = space.width
    cols = np.zeros((2, w, (w - 1) // 2))
    ends = (1, space.core, w - space.released, w)
    for start, stop in zip(ends[:-1], ends[1:], strict=True):
        if stop == start:
            continue
        block = slice(start, stop)
        values = weight * space.phi[:, 0, block]
        R = np.linalg.lstsq(values, values[index], rcond=None)[0]
        eigen, vectors = np.linalg.eigh((R + R.T) / 2)
        n = len(eigen) // 2
        if not np.allclose(eigen, np.repeat([-1, 1], n), rtol=0, atol=1e-7):
            raise ArithmeticError("The angular block has no complete pair of reflection parities.")
        selected = slice(start // 2, stop // 2)
        cols[0, block, selected] = vectors[:, n:]
        cols[1, block, selected] = vectors[:, :n]
    return cols


@dataclass(slots=True)
class Pair:
    """Axial and radial slots use even functions, azimuthal slots odd ones."""

    columns: np.ndarray
    free: np.ndarray
    retained: np.ndarray

    @property
    def width(self):
        return self.columns.shape[-1]

    @property
    def fixed(self):
        return np.flatnonzero(~self.retained)

    def expand(self, v):
        """Lift a vector or an action back into the original free-coordinate order."""
        q = np.zeros(self.retained.shape)
        q[self.retained] = v
        full = np.empty(self.free.shape)
        for i in range(6):
            full[i::6] = q[i::6] @ self.columns[i // 4].T
        return full[self.free]


def pair(space, angle, size, fixed, ties):
    """Intersect the reflection basis with the actual cut and slope constraints."""
    if ties or space.pair is None or space.pair.shape[1] != 2:
        raise ValueError("Reflection pairing needs a conjugate phase pair without pole ties.")
    columns = _columns(space, angle)
    free = np.ones((size, space.width), dtype=bool)
    free.flat[fixed] = False
    if np.any(free[:, 0]) or np.any(free[:, 1::2] != free[:, 2::2]):
        raise ArithmeticError("Cannot pair the constrained angular coordinates.")
    retained = free[:, 1::2]
    for i in range(6):
        # Every retained vector and its opposite parity must satisfy the
        # original conditions. Half the dimension is then sufficient.
        for mask in np.unique(free[i::6], axis=0):
            if np.any(columns[:, ~mask][:, :, mask[1::2]]):
                raise ArithmeticError("Reflection would violate an angular constraint.")
    return Pair(columns, free, retained)
