"""Angular trial functions on a sector, including bonded interface curvature.

Piecewise polynomials use the periodic Bernoulli convention of Batenkov
and Yomdin (2012, Algebraic Fourier reconstruction of piecewise smooth
functions). The edge locations are known. Their amplitudes are unknowns
of the weak shell equations. Keep all three components C1 for finite
rotations. Derivatives are with respect to the positive physical azimuth.
"""

from __future__ import annotations

from collections import OrderedDict
from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
from math import ceil
from weakref import ref

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import roots_legendre

from tensyl.shells.element import harmonics

TAU = 2 * np.pi


class AngularCache:
    """Keep the angular geometry between neighboring designs in one sweep.

    A tapered land can need a different rule at every meridian station.
    Limit both the number of geometries and the bytes in their arrays.
    """

    def __init__(self):
        self._entries = OrderedDict()
        self._bytes = 0

    @contextmanager
    def activate(self):
        token = _active.set(self)
        try:
            yield self
        finally:
            _active.reset(token)

    def get(self, key):
        if key in self._entries:
            self._entries.move_to_end(key)
            return self._entries[key][0]
        return None

    def keep(self, key, value, size):
        budget = 64 * 1024**2
        if size > budget:
            return
        while len(self._entries) >= 64 or self._bytes + size > budget:
            _, (_, used) = self._entries.popitem(last=False)
            self._bytes -= used
        self._entries[key] = value, size
        self._bytes += size


_active: ContextVar[AngularCache | None] = ContextVar("angular_cache", default=None)


def space(orders, repeat, angles, knots=(), *, cutoff=None, sector=None, phase=0, owners=()):
    """Reuse a trial space only when its quadrature and edge record agree."""
    cache = _active.get()
    if cache is not None:
        key = (
            tuple(orders),
            repeat,
            angles,
            tuple(knots),
            cutoff,
            None if sector is None else ref(sector),
            phase,
            tuple(tuple(row.items()) for row in owners),
        )
        if (saved := cache.get(key)) is not None:
            return saved
    result = Angular(
        orders, repeat, angles, knots, cutoff=cutoff, sector=sector, phase=phase, owners=owners
    )
    if cache is not None:
        size = sum(a.nbytes for a in vars(result).values() if isinstance(a, np.ndarray))
        cache.keep(key, result, size)
    return result


def policy(value):
    if value not in ("auto", "off", "fixed"):
        raise ValueError("Use enrichment='auto', 'off' or 'fixed'.")
    return value


def edges(base, repeat, loads=(), *, owners=None):
    """One set of stationary knots shared across connected parts.

    Put knots at physical edge angles. For changing radius use a dictionary
    of fixed angles at the ends and middle. This keeps meridional derivatives
    exact for this space. Physical integration still follows the actual cut.
    """
    period = TAU / repeat
    locations = []

    def add(pattern, radius, kind, owner):
        if pattern.count % repeat:
            raise ValueError("The selected sector excludes a load harmonic.")
        half = np.unique(pattern.aperture(radius)) / 2
        centers = pattern.angle + np.arange(pattern.count // repeat) * pattern.period
        for center in centers:
            for angle in np.r_[center - half, center + half] % period:
                locations.append(angle)
                if owners is not None:
                    owners.append(dict(kind=kind, owner=owner, angle=float(angle)))

    for (part, name), band in base.assembly.region_map.items():
        shell = base.assembly.parts[part]
        if (
            np.array_equal(band.section.abd, shell.section.abd)
            and band.section.areal_mass == shell.section.areal_mass
            and (
                band.section.thermal is shell.section.thermal
                or (
                    band.section.thermal is not None
                    and shell.section.thermal is not None
                    and np.array_equal(
                        band.section.thermal.equivalent_load(1.0),
                        shell.section.thermal.equivalent_load(1.0),
                    )
                )
            )
        ):
            continue
        u = np.linspace(band.start, band.end, 3)
        add(band, base.assembly.at(part, u=u).radius, "wall", f"{part}/{name}")
    stage = base.is_graph
    if stage:
        for owner, (_, radius, law) in zip(
            base.coordinates.pad_names, base.coordinates.pads, strict=True
        ):
            add(law.pattern, radius, "attachment", owner)
    for index, action in enumerate(loads):
        if getattr(action, "pattern", None) is None:
            continue
        if stage:
            radius = base.layout.rings[action.at].radius
        else:
            at = action.at
            node = (0 if at == "start" else -1) if isinstance(at, str) else at._node(base._mesh)
            radius = base._mesh.nodes[node, 1]
        add(action.pattern, radius, "load", f"{index}/{action.at}")
    return unique(locations, period)


def unique(values, period):
    tol = 64 * np.finfo(float).eps * TAU
    x = np.sort(np.asarray(values) % period)
    if not x.size:
        return ()
    x = x[np.r_[True, np.diff(x) > tol]]
    if len(x) > 1 and period + x[0] - x[-1] < tol:
        x = x[:-1]
    return tuple(map(float, x))


@lru_cache(maxsize=128)
def rule(n):
    return roots_legendre(n)


def quadrature(cuts, order, minimum):
    """Integrate on smooth pieces, including products up to four waves."""
    x = []
    weights = []
    total = cuts[-1] - cuts[0]
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        half = (b - a) / 2
        nodes, w = rule(max(12 + ceil(2.6 * order * half), ceil(minimum * (b - a) / total)))
        x.append((a + b) / 2 + nodes * half)
        weights.append(w * half / total)
    return np.concatenate(x), np.concatenate(weights)


def jets(x, knots, period, rounding=0.0):
    """Periodic B3/3! and B4/4! and their first two derivatives."""
    y = ((np.asarray(x)[..., None] - knots) / period) % 1.0
    t = y - 0.5
    b1 = t
    b2 = (t * t - 1 / 12) / 2
    b3 = t * (t * t - 0.25) / 6
    b4 = ((t * t - 0.25) ** 2 - 1 / 30) / 24
    main = np.stack(
        [
            np.concatenate([b3, b4], axis=-1),
            np.concatenate([b2, b3], axis=-1) / period,
            np.concatenate([b1, b2], axis=-1) / period**2,
        ],
        axis=-2,
    )
    if not rounding:
        return main
    # The in-plane derivative of periodic B2 has a unit jump. Round
    # |y| inside h by (y²/h+h)/2. The resulting narrow ramp keeps
    # displacement and the deformed normal continuous in every component.
    h = rounding / period
    d = np.where(y > 0.5, y - 1, y)
    inside = abs(d) < h
    smooth = np.stack(
        [
            np.where(inside, b2 - (abs(d) - h) ** 2 / (4 * h), b2),
            np.where(inside, d * (1 - 0.5 / h), b1) / period,
            np.where(inside, 1 - 0.5 / h, 1.0) / period**2,
        ],
        axis=-2,
    )
    return np.concatenate([main, smooth], axis=-1)


class Angular:
    """The actual integration points, mean weights, basis and dual projection."""

    def __init__(
        self, orders, repeat, angles, knots=(), *, cutoff=None, sector=None, phase=0, owners=()
    ):
        self.minimum = angles
        self.owners = tuple(owners)
        self.sector_record = sector.record() if sector is not None else None
        self.orders = tuple(orders)
        self.repeat = repeat
        self.period = TAU / repeat
        self.knots = unique(knots, self.period)
        self.core = 2 * len(orders) - 1
        self.breaks = self.knots
        self.phase = phase
        self.rounding = 0.0
        if self.knots and (sector.rounding if sector is not None else len(self.knots) % 2 == 0):
            gap = min(np.diff([*self.knots, self.knots[0] + self.period]))
            self.rounding = sector.rounding if sector is not None else gap * 0.002
            self.breaks = unique(
                [v + d * self.rounding for v in self.knots for d in (-1, 0, 1)], self.period
            )
        self.width = self.core + (3 if self.rounding else 2) * len(self.knots)
        # All edge functions obey the same pole conditions as n >= 3.

        self.cutoff = max(orders[-1], cutoff or 0)
        if not self.knots:
            self.theta = np.arange(angles) * (self.period / angles)
            self.weights = np.full(angles, 1 / angles)
        else:
            self.theta, self.weights = quadrature(
                (*self.breaks, self.breaks[0] + self.period), self.cutoff, angles
            )
            mixing = np.eye(self.width - self.core)
            if sector is not None:
                copies = sector.repeat // repeat
                self.theta = np.concatenate(
                    [sector.theta + i * sector.period for i in range(copies)]
                )
                self.weights = np.tile(sector.weights / copies, copies)
                self.rounding = sector.rounding
                if phase:
                    # Restrict the real column span by the rotation's
                    # irreducible phase pair. Alternating sectors have
                    # just one independent real character.
                    angle = TAU * phase * np.arange(copies) / copies
                    pair = np.cos(angle)[:, None]
                    if 2 * phase != copies:
                        pair = np.column_stack([pair, np.sin(angle)])
                    # Locate each translated knot even across the 0/2π seam.
                    columns = []
                    for k in sector.knots:
                        group = np.zeros((len(self.knots), pair.shape[1]))
                        for j in range(copies):
                            d = np.asarray(self.knots) - k - j * sector.period
                            group[np.argmin(abs(np.sin(d / 2)))] = pair[j]
                        columns.append(group)
                    mixing = np.kron(np.eye(3 if self.rounding else 2), np.column_stack(columns))
                    self.width = self.core + mixing.shape[1]
            self.mixing = mixing
            x = harmonics.basis(orders, self.theta)[:, 0]
            a = jets(self.theta, self.knots, self.period, self.rounding)[:, 0] @ mixing
            # QR on the weighted values avoids forming normal equations for
            # closely spaced edges. The transform also applies to derivatives.
            w = np.sqrt(self.weights[:, None])
            self.low = np.linalg.lstsq(x * w, a * w, rcond=None)[0]
            q = (a - x @ self.low) * w
            r = np.linalg.qr(q, mode="r")
            # Dependence is a test of column directions. Raw Bernoulli
            # amplitudes differ by orders of magnitude on a tapered strip.
            # Keep the independent projection check on the actual basis.
            norms = np.linalg.norm(r, axis=0)
            if not np.all(norms > 0) or np.linalg.cond(r / norms) > 1e10:
                raise ArithmeticError("Dependent angular enrichments. Check adjacent edges.")
            self.high = solve_triangular(r, np.eye(len(r))) / np.sqrt(2.0)
            self.drift = np.linalg.lstsq(x * w, q @ self.high, rcond=None)[0]
        self.constraints = (*self.orders, *(3 for _ in range((self.width - self.core) // 2)))
        self.phi = self.at(self.theta)
        self.project = self.phi[:, 0] * self.weights[:, None]
        self.project[:, 1:] *= 2.0
        if self.knots:
            error = np.linalg.norm(self.project.T @ self.phi[:, 0] - np.eye(self.width), np.inf)
            if not error < 2e-6:
                raise ArithmeticError(f"Unresolved angular projection ({error:.2g}).")

    def record(self):
        """Inputs for reconstructing the current angular approximation."""
        return dict(
            orders=list(self.orders),
            repeat=self.repeat,
            knots=list(self.knots),
            rounding=float(self.rounding),
            columns=self.width,
            points=len(self.theta),
            cutoff=self.cutoff,
            phase=self.phase,
            minimum=self.minimum,
            owners=[dict(row) for row in self.owners],
            sector=self.sector_record,
        )

    @classmethod
    def from_record(cls, record):
        """Rebuild a recorded basis including the quadrature of a cyclic block."""
        sector = record["sector"]
        result = cls(
            record["orders"],
            record["repeat"],
            record["minimum"],
            record["knots"],
            cutoff=record["cutoff"],
            phase=record["phase"],
            owners=record["owners"],
            sector=None if sector is None else cls.from_record(sector),
        )
        if (result.width, len(result.theta), result.rounding) != (
            record["columns"],
            record["points"],
            record["rounding"],
        ):
            raise ValueError("Angular replay changed rank, quadrature or slope transition.")
        return result

    def at(self, theta):
        main = harmonics.basis(self.orders, theta)
        if not self.knots:
            return main
        add = (
            jets(theta, self.knots, self.period, self.rounding) @ self.mixing - main @ self.low
        ) @ self.high
        return np.concatenate([main, add - main @ self.drift], axis=-1)

    def extend(self, orders, angles, repeat, cutoff=None, *, phase=0):
        if self.repeat % repeat:
            raise ValueError("Use a compatible angular sector.")
        knots = [k + j * self.period for j in range(self.repeat // repeat) for k in self.knots]
        sector = None
        if self.knots and self.repeat > repeat:
            sector = space(
                self.orders,
                self.repeat,
                ceil(angles * repeat / self.repeat),
                self.knots,
                cutoff=max(orders[-1], cutoff or 0),
            )
        owners = [
            dict(row, angle=row["angle"] + j * self.period)
            for j in range(self.repeat // repeat)
            for row in self.owners
        ]
        return space(
            orders, repeat, angles, knots, cutoff=cutoff, sector=sector, phase=phase, owners=owners
        )

    def phases(self, theta, repeat, k):
        """Two quadratures reproduce the mean bilinear work over every sector."""
        f = self.at(theta)
        f[..., 0] = 0.0
        if 2 * k == repeat:
            return np.expand_dims(f, axis=-4)
        a = TAU * k / repeat
        g = self.at(theta + TAU / repeat)
        g[..., 0] = 0.0
        return np.stack([f, (g - np.cos(a) * f) / np.sin(a)], axis=-4) / np.sqrt(2.0)

    def transfer(self, old, q):
        """Project the same physical motion onto the refined basis."""
        cols = harmonics.columns(old.orders, self.orders)
        if old.knots:
            if not self.knots:
                raise ValueError("Keep enrichment when transferring an enriched state.")
            if (
                old.orders == self.orders
                and old.knots == self.knots
                and old.repeat == self.repeat
                and old.phase == self.phase
                and np.array_equal(old.theta, self.theta)
            ):
                return q.copy()
            # Copy common Fourier coordinates exactly. Even a tiny
            # quadrature leakage of rigid translation into an edge column
            # can create appreciable artificial bending work.
            edges = old.at(self.theta)[:, :, old.core :]
            add = edges[:, 0].T @ self.project
            if old.repeat != self.repeat or old.phase != self.phase:
                # A displacement projection loses digits on closely
                # spaced knots. Fit the curvature of the same motion
                # after removing only the newly admitted Fourier terms.
                # The shared coefficients include the integration constant.
                add[:, cols] = 0
                target = edges[:, 2] - self.phi[:, 2, : self.core] @ add[:, : self.core].T
                w = np.sqrt(self.weights[:, None])
                basis = w * self.phi[:, 2, self.core :]
                fit, _, rank, _ = np.linalg.lstsq(basis, w * target, rcond=None)
                if rank != basis.shape[1]:
                    raise ArithmeticError("Unresolved edge curvature in the extended basis.")
                add[:, self.core :] = fit.T
            out = q[..., old.core :] @ add
            out[..., cols] = q[..., : old.core]
            return out
        a = np.zeros((*q.shape[:-1], self.width))
        a[..., cols] = q
        return a

    def args(self, args):
        if not self.knots:
            return args
        return (*args[:2], args[2][..., None] * self.weights, *args[3:])

    def gram(self, pattern, radius):
        if not self.knots:
            return pattern.gram(radius, self.orders)
        a, w = self.arc(pattern, radius)
        b = self.at(a)[:, 0]
        return b.T @ (w[:, None] * b)

    def load(self, pattern, radius, measure):
        if not self.knots:
            return pattern.projection(radius, self.orders, measure)
        a, w = self.arc(pattern, radius)
        scale = (
            radius
            if measure == "per_length"
            else 1 / (pattern.count * float(pattern.aperture(radius)))
        )
        return scale * w @ self.at(a)[:, 0]

    def arc(self, pattern, radius, minimum=0, *, individual=False):
        width = float(pattern.aperture(radius))
        points = []
        weights = []
        if not individual and pattern.count % self.repeat:
            raise ValueError("The selected sector excludes a load harmonic.")
        for j in range(1 if individual else pattern.count // self.repeat):
            a = pattern.angle + j * pattern.period - width / 2
            inner = (np.asarray(self.breaks) - a) % self.period
            inner = np.sort(inner[(inner > 1e-13) & (inner < width - 1e-13)])
            x, w = quadrature([a, *(a + inner), a + width], self.cutoff, minimum)
            points.append(x)
            weights.append(w * width / (TAU if individual else self.period))
        return np.concatenate(points), np.concatenate(weights)


def side_angles(bands, radius, theta, region):
    """Take a one-sided curvature limit at an exact material edge."""
    t = np.asarray(theta).copy()
    for b in bands:
        safe = np.maximum(radius, 2 * b.width / b.period) if b.width is not None else radius
        half = b.period / 2
        local = (theta - b.angle + half) % b.period - half
        hit = np.abs(np.abs(local) - 0.5 * b.aperture(safe)) < 1e-13
        if region in (b.name, "acreage"):
            t = np.where(hit, t + np.sign(local) * (1 if region == "acreage" else -1) * 1e-11, t)
    return t
