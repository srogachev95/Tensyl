"""Phase sampling and mode reconstruction without importing the numerical backend."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core.typing import FloatArray
from tensyl.walls.state import _readonly, _real

if TYPE_CHECKING:
    from tensyl.periodic._orthogrid import OrthogridCell
    from tensyl.walls.state import SectionState


def phase_grid(divisions: int = 4) -> FloatArray:
    """Return a square phase lattice in radians, removing only conjugate duplicates.

    Use an even number of divisions per full turn. Two gives the four
    real phases. Four gives ten independent points including both shear
    directions. Refine independently of the plate span counts.
    """
    if type(divisions) is not int or divisions < 2 or divisions % 2:
        raise ValueError("Use an even integer of at least two divisions per full turn.")
    m = divisions // 2
    pairs = [(i, j) for i in range(m + 1) for j in range(0 if i in (0, m) else 1 - m, m + 1)]
    return _readonly(np.array(pairs, dtype=float) / m * np.pi)


@dataclass(frozen=True, slots=True, eq=False)
class LocalMode:
    """A Bloch wave on the skin and webs, normalized by maximum control displacement."""

    phase: tuple[float, float]
    energy_fractions: Mapping[str, float]
    residual: float
    _cell: OrthogridCell = field(repr=False)
    _coefficients: np.ndarray = field(repr=False)

    def at(
        self,
        plate: str,
        *,
        a: ArrayLike,
        b: ArrayLike,
        tile: tuple[int, int] = (0, 0),
        angle: float = 0.0,
    ) -> FloatArray:
        """Real displacement along (1, 2, outward) at physical plate coordinates.

        Coordinates are local to one repeat and broadcast. tile advances
        by integer repeats in (1, 2). angle selects the complex wave phase
        in radians, holding the origin and mode normalization fixed.
        """
        names = ("skin", "stringer", "ring")
        if plate not in names:
            raise ValueError("Choose 'skin', 'stringer' or 'ring'.")
        if len(tile) != 2 or any(type(n) is not int for n in tile):
            raise ValueError("Use two integer tile indices along axes 1 and 2.")
        c = self._cell
        i = names.index(plate)
        patch = c.plates[i]
        a, b = np.broadcast_arrays(_real(a, "a"), _real(b, "b"))

        def values(axis, coordinate):
            s = coordinate.ravel() / c.scale
            lo, hi = axis.B.t[[0, -1]]
            tol = 32 * np.finfo(float).eps
            if np.any((s < lo - tol) | (s > hi + tol)):
                raise ValueError(f"Coordinates fall outside the {plate} plate.")
            return axis.B(np.clip(s, lo, hi))

        shift = _real(angle, "angle")
        if shift.ndim:
            raise ValueError("Use one phase angle in radians.")
        rotation = np.exp(1j * (float(shift) + np.dot(tile, self.phase)))
        q = (self._coefficients[c.sl[i]] * rotation).real.reshape(3, patch.A.n, patch.B.n)
        result = np.einsum(
            "pi,pj,kij->pk", values(patch.A, a), values(patch.B, b), q, optimize=True
        )
        result[:, 2] *= c.side
        return _readonly(result.reshape(a.shape + (3,)))


@dataclass(frozen=True, slots=True, eq=False)
class LocalBuckling:
    """Smallest positive local multiplier on a finite set of phase pairs.

    Infinity means the sampled pencil has no positive crossing. A grid-line
    support excludes waves that move those lines transversely. Both phase
    coverage and support affect how the result can be used.
    """

    support: str
    phases: FloatArray = field(repr=False)
    factors: FloatArray = field(repr=False)
    mode: LocalMode | None
    increment: SectionState = field(repr=False)
    preload: SectionState | None = field(repr=False)

    @property
    def factor(self) -> float:
        """Minimum over the requested phase pairs."""
        return float(np.min(self.factors))

    def neighborhood(self, *, step: float) -> FloatArray:
        """Return a three by three phase grid about the controlling sample.

        The step is in radians. Wrap at the boundaries of the reciprocal
        cell. A local refinement can miss a different basin.
        """
        if self.mode is None:
            raise ValueError("No positive buckling factor to refine.")
        spacing = _real(step, "step")
        if spacing.ndim or not 0.0 < float(spacing) < np.pi:
            raise ValueError("Choose a phase step strictly between zero and pi.")
        offsets = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)])
        values = self.mode.phase + spacing * offsets
        return _readonly(
            np.where(abs(values) <= np.pi, values, (values + np.pi) % (2 * np.pi) - np.pi)
        )
