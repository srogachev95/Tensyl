"""Clamped polynomials and their two-scale complement on a bonded shell.

Differentiate twice. A clamped polynomial of degree p has curvature of
degree p-2 with zero mean and zero first moment. On the two children the
orthogonal complement of *all* coarse curvatures already satisfies both
moment conditions. Integrating it twice gives p-1 details with no endpoint
motion. See the derivation in the six-land validation chapter.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import legint, legval, legvander
from scipy.special import roots_legendre

from tensyl.shells.element.mesh import hermite_basis

type Cell = tuple[int, int]


@lru_cache(maxsize=24)
def _integrals(degree):
    # Unit interval t, orthonormal curvatures sqrt(2n+1) P_n(2t-1).
    curvature = np.diag(np.sqrt(2 * np.arange(degree - 1) + 1.0))
    slope = legint(curvature, lbnd=-1, scl=0.5)
    return legint(slope, lbnd=-1, scl=0.5), slope, curvature


def parent(t, degree):
    """Value, slope and curvature with respect to t in [0, 1]."""
    values = np.stack(
        [np.moveaxis(legval(2 * np.asarray(t) - 1, c[:, 2:]), 0, -1) for c in _integrals(degree)],
        axis=-2,
    )
    return _clamp(np.asarray(t), values)


def _clamp(t, values):
    ends = (t == 0) | (t == 1)
    values[..., :2, :] = np.where(ends[..., None, None], 0, values[..., :2, :])
    return values


@lru_cache(maxsize=24)
def complement(degree):
    """Columns in the two normalized child curvature bases."""
    if type(degree) is not int or degree < 3:
        raise ValueError("Use polynomial degree at least three.")
    x, w = roots_legendre(degree)
    scales = np.sqrt(2 * np.arange(degree - 1) + 1.0)
    child = legvander(x, degree - 2) * scales
    pieces = []
    for side in (-1, 1):
        coarse = legvander((x + side) / 2, degree - 2) * scales
        pieces.append((child.T * w) @ coarse / np.sqrt(8.0))
    q, _ = np.linalg.qr(np.vstack(pieces), mode="complete")
    result = q[:, degree - 1 :]
    result.setflags(write=False)
    return result


def detail(t, degree, *, side="right"):
    """Integrate the two curvature pieces, carrying midpoint value and slope."""
    left, right = np.split(complement(degree), 2)
    t = np.asarray(t)
    half = t >= 0.5 if side == "right" else t > 0.5
    y = np.where(half, 2 * t - 1, 2 * t)
    coefficients = _integrals(degree)
    out = []
    for derivative, c in enumerate(coefficients):
        v = np.moveaxis(legval(2 * y - 1, c), 0, -1)
        jet = np.where(half[..., None], v @ right, v @ left)
        if derivative < 2:
            carry = legval(1, c) @ left
            if derivative == 0:
                carry = carry + y[..., None] * (legval(1, coefficients[1]) @ left)
            jet += half[..., None] * carry
        out.append(jet * (np.sqrt(2.0) * 2 ** (derivative - 2)))
    return _clamp(t, np.stack(out, axis=-2))


@dataclass(frozen=True, slots=True)
class Interval:
    """One support on a sector. A cell is (level, index) in the dyadic tree."""

    owner: str
    start: float
    length: float
    degree: int
    cells: tuple[Cell, ...] = ()
    release: bool = False
    shared_end: bool = False

    def __post_init__(self):
        if not self.owner or not np.isfinite([self.start, self.length]).all() or self.length <= 0:
            raise ValueError("A compact support needs an owner and a positive finite length.")
        if type(self.degree) is not int or self.degree < 3:
            raise ValueError("Use polynomial degree at least three.")
        if len(set(self.cells)) != len(self.cells):
            raise ValueError("Duplicate detail.")
        for level, index in self.cells:
            if (
                type(level) is not int
                or type(index) is not int
                or level < 0
                or not 0 <= index < 2**level
            ):
                raise ValueError("Invalid detail cell.")
            if level and (level - 1, index // 2) not in self.cells:
                raise ValueError("Include the parent of every detail.")

    @property
    def traces(self):
        return 2 - int(self.shared_end) if self.release else 0

    @property
    def breaks(self):
        yield self.start
        yield self.start + self.length
        for level, index in self.cells:
            yield self.start + (index + 0.5) * self.length / 2**level

    def record(self):
        return dict(
            owner=self.owner,
            start=self.start,
            length=self.length,
            degree=self.degree,
            cells=[list(cell) for cell in self.cells],
            release=self.release,
            **({"shared_end": True} if self.shared_end else {}),
        )

    def at(self, theta, period, *, side="right"):
        """Return continuous-slope columns and the owned in-plane traces separately."""
        x = np.asarray(theta)
        d = (x.ravel() - self.start) % period
        # Reduction across the angular origin can miss a boundary by one ulp.
        tol = 16 * np.finfo(float).eps * period
        d[np.minimum(d, period - d) < tol] = 0.0
        d[abs(d - self.length) < tol] = self.length
        if side == "left":
            d[d == 0] = period
        active = (d <= self.length) if side == "left" else (d < self.length)
        t = d[active] / self.length
        size = self.degree - 3 + len(self.cells) * (self.degree - 1)
        values = np.zeros((d.size, 3, size))
        scales = self.length ** -np.arange(3, dtype=float)
        if self.degree > 3:
            values[active, :, : self.degree - 3] = parent(t, self.degree) * scales[:, None]
        first = self.degree - 3
        for level, index in self.cells:
            n = 2**level
            u = t * n - index
            nearest = np.rint(2 * u) / 2
            u = np.where(abs(u - nearest) < n * tol / self.length, nearest, u)
            inner = (u > 0) & (u <= 1) if side == "left" else (u >= 0) & (u < 1)
            scale = (n / self.length) ** np.arange(3)
            last = first + self.degree - 1
            values[np.flatnonzero(active)[inner], :, first:last] = (
                detail(u[inner], self.degree, side=side) * scale[:, None]
            )
            first = last
        traces = np.zeros((d.size, 3, self.traces))
        if self.release:
            h = np.stack(hermite_basis(t, 0.0), axis=1)
            traces[active] = h[:, :, 1::2][:, :, : self.traces] * (scales * self.length)[:, None]
        return (values.reshape(*x.shape, 3, size), traces.reshape(*x.shape, 3, traces.shape[-1]))


@dataclass(frozen=True, slots=True)
class Fit:
    """Experimental linear trial. Select individual cells by interval name.

    A patch name has the form part/land:copy:stock, :left or :right.
    Reach is measured on the full clear panel. The cap is in radians.
    """

    stock: int = 6
    panel: int = 7
    reach: float = 0.125
    cap: float = np.pi / 24
    details: tuple[tuple[str, int, int], ...] = ()
    sharp: bool = True
    reflect: bool = False

    def check_geometry(self, base):
        if self.sharp and (
            base.is_graph or len(base.assembly.parts) != 1 or base.start is None or base.end is None
        ):
            raise ValueError("The sharp bond needs a single shell with two open cuts.")
        if self.sharp and np.ptp(base._mesh.reference[..., 0]) != 0:
            raise ValueError("Use continuous slopes on a taper. The sharp bond needs a cylinder.")

    def intervals(self, base, repeat, owners):
        self.check_geometry(base)
        if not 0 <= self.reach < 0.5 or not 0 < self.cap < np.pi:
            raise ValueError("Check the compact panel reach and cap.")
        period = 2 * np.pi / repeat
        strips = []
        for (part, name), band in base.assembly.region_map.items():
            if not any(row["owner"] == f"{part}/{name}" for row in owners):
                continue
            if self.sharp and (band.start or band.end != 1):
                raise ValueError("A sharp linear bond requires continuous longitudinal stock.")
            r = base.assembly.at(part, u=(band.start + band.end) / 2).radius
            width = float(band.aperture(r))
            for j in range(band.count // repeat):
                start = (band.angle + j * band.period - width / 2) % period
                strips.append((start, width, f"{part}/{name}:{j}"))
        result = self._supports(sorted(strips), period)
        if {name for name, _, _ in self.details}.difference(i.owner for i in result):
            raise ValueError("Unknown or inactive detail support.")
        return result

    def _supports(self, strips, period):
        result = []

        def put(owner, start, length, degree, release=False, shared_end=False):
            cells = tuple(sorted((level, i) for s, level, i in self.details if s == owner))
            result.append(Interval(owner, start, length, degree, cells, release, shared_end))

        for j, (start, length, owner) in enumerate(strips):
            end = start + length
            other, _, neighbor = strips[(j + 1) % len(strips)]
            clear = other + (period if j == len(strips) - 1 else 0) - end
            tolerance = 64 * np.finfo(float).eps * 2 * np.pi
            if clear < -tolerance:
                raise ValueError("Overlapping compact supports need a common partition.")
            # At a common edge the following strip owns the single
            # derivative difference. Both strips keep their own bubbles.
            shared = clear <= tolerance
            put(owner + ":stock", start, length, self.stock, self.sharp, shared)
            if shared:
                continue
            reach = min(self.cap, self.reach * clear)
            if reach:
                put(owner + ":right", end, reach, self.panel)
                put(neighbor + ":left", end + clear - reach, reach, self.panel)
        return tuple(result)
