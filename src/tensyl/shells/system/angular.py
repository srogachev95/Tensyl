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
from dataclasses import dataclass, replace
from functools import lru_cache
from math import ceil
from weakref import ref

import numpy as np
from scipy.linalg import qr, solve_triangular
from scipy.special import roots_legendre

from tensyl.shells.element import harmonics
from tensyl.shells.element.mesh import hermite_basis
from tensyl.shells.system import edge_tail
from tensyl.shells.system.compact import Interval

TAU = 2 * np.pi


@dataclass(frozen=True, slots=True)
class FieldConstraints:
    """Only Fourier orders occur in cosine and sine pairs.

    Local functions each carry one real coefficient. All take the
    regular pole limits of harmonics of order three or higher.
    """

    orders: tuple[int, ...]
    local: int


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


def space(
    orders, repeat, angles, knots=(), *, cutoff=None, sector=None, phase=0, owners=(), intervals=()
):
    """Reuse a trial space only when its quadrature and edge record agree."""
    cache = _active.get()
    if cache is not None:
        key = (
            tuple(orders),
            repeat,
            angles,
            tuple(knots),
            tuple(intervals),
            cutoff,
            None if sector is None else ref(sector),
            phase,
            tuple(tuple(row.items()) for row in owners),
        )
        if (saved := cache.get(key)) is not None:
            return saved
    result = Angular(
        orders,
        repeat,
        angles,
        knots,
        cutoff=cutoff,
        sector=sector,
        phase=phase,
        owners=owners,
        intervals=intervals,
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
            np.array_equal(band.wall.abd, shell.wall.abd)
            and band.wall.areal_mass == shell.wall.areal_mass
            and (
                band.wall.thermal is shell.wall.thermal
                or (
                    band.wall.thermal is not None
                    and shell.wall.thermal is not None
                    and np.array_equal(
                        band.wall.thermal,
                        shell.wall.thermal,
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


def quadrature(cuts, order, minimum, floor=0):
    """Integrate on smooth pieces, including products up to four waves."""
    x = []
    weights = []
    total = cuts[-1] - cuts[0]
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        half = (b - a) / 2
        nodes, w = rule(max(floor, 12 + ceil(2.6 * order * half), ceil(minimum * (b - a) / total)))
        x.append((a + b) / 2 + nodes * half)
        weights.append(w * half / total)
    return np.concatenate(x), np.concatenate(weights)


def jets(x, knots, period, rounding=0.0, *, side=None, tail=0):
    """Periodic B3/3! and B4/4! and their first two derivatives."""
    y = ((np.asarray(x)[..., None] - knots) / period) % 1.0
    if side is not None:
        hit = np.minimum(y, 1 - y) < 16 * np.finfo(float).eps
        y = np.where(hit, float(side == "left"), y)
    if tail:
        if rounding:
            raise ValueError("The Fourier remainder requires sharp edges.")
        b4, b3, b2, b1 = np.moveaxis(edge_tail.remainder(y, tail), -1, 0)
        return np.stack(
            [
                np.concatenate(pair, axis=-1) / period**i
                for i, pair in enumerate(((b3, b4), (b2, b3), (b1, b2)))
            ],
            axis=-2,
        )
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


def _nodal_jets(theta, knots, period, rounding, phase, side):
    """Span B3 and B4 with periodic C1 cubics and a common fourth derivative.

    Differences of nearly coincident Bernoulli columns lose precision on
    a curved strip. Interpolate their values and slopes locally instead.
    The constant already belongs to the Fourier block. In the periodic
    family replace one nodal value with the missing quartic bubble. The
    common fourth derivative vanishes under nonzero phase projection.
    """
    values, slopes = nodal_basis(theta, knots, period, side, quartic=not phase)
    smooth = jets(theta, knots, period, rounding, side=side)[..., 2 * len(knots) :]
    return np.concatenate((values, slopes, smooth), axis=-1)


def nodal_basis(theta, knots, period, side, *, quartic=False):
    """Periodic Hermite values and physical slopes with a specified one-sided curvature."""
    x = np.asarray(theta)
    k = np.asarray(knots)
    offset = (x[..., None] - k) % period
    tol = 16 * np.finfo(float).eps * period
    hit = np.minimum(offset, period - offset) < tol
    offset = np.where(hit, period if side == "left" else 0.0, offset)
    h = np.diff(np.r_[k, k[0] + period])
    active = offset <= h + tol if side == "left" else offset < h - tol
    t = np.where(active, np.minimum(1, offset / h), 0.0)
    H = np.stack(hermite_basis(t, 0.0), axis=-3)
    H *= (active[..., None, :] * h ** (-np.arange(3.0)[:, None]))[..., None]
    values = H[..., 0] + np.roll(H[..., 2], 1, axis=-1)
    slopes = h * H[..., 1] + np.roll(h * H[..., 3], 1, axis=-1)
    if quartic:
        z = t * (1 - t)
        bubble = np.stack([z * z * h**4, 2 * z * (1 - 2 * t) * h**3, (2 - 12 * z) * h**2], axis=-2)
        values[..., 0] = (bubble * active[..., None, :]).sum(axis=-1)
    return values, slopes


def _legacy_transform(q):
    r = np.linalg.qr(q, mode="r")
    # Dependence is a test of column directions. Raw Bernoulli
    # amplitudes differ by orders of magnitude on a tapered strip.
    # Keep the independent projection check on the actual basis.
    norms = np.linalg.norm(r, axis=0)
    if not np.all(norms > 0) or np.linalg.cond(r / norms) > 1e10:
        raise ArithmeticError("Dependent angular enrichments. Check adjacent edges.")
    return solve_triangular(r, np.eye(len(r))) / np.sqrt(2.0)


def _orthogonalize(q, protected, released):
    """Pivot within each admissible block after protecting the Fourier columns."""
    width = q.shape[1]
    result = np.zeros((width, width))
    result[:protected, :protected] = np.sqrt(2.0) * _legacy_transform(q[:, :protected])
    for start, stop in ((protected, width - released), (width - released, width)):
        if stop == start:
            continue
        group = np.eye(width)[:, start:stop]
        if start:
            earlier = result[:, :start]
            for _ in range(2):
                group -= earlier @ ((q @ earlier).T @ (q @ group))
        remainder = q @ group
        scale = np.linalg.norm(remainder, axis=0)
        if np.any(scale == 0) or len(q) < stop:
            raise ArithmeticError("Dependent compact functions or slope traces.")
        _, r, pivots = qr(remainder / scale, mode="economic", pivoting=True)
        if np.linalg.cond(r) > 1e10:
            raise ArithmeticError(f"Angular rank loss among columns {start} to {stop - 1}.")
        inverse = solve_triangular(r, np.eye(len(r)))
        result[:, start:stop] = (group / scale)[:, pivots] @ inverse
    return result / np.sqrt(2.0)


class Angular:
    """The actual integration points, mean weights, basis and dual projection."""

    phase_extra = 0
    complete_partition = False
    reflection_angle: float | None = None

    def __init__(
        self,
        orders,
        repeat,
        angles,
        knots=(),
        *,
        cutoff=None,
        sector=None,
        phase=0,
        owners=(),
        intervals=(),
        tail=None,
        nodal=None,
    ):
        self.intervals = tuple(intervals)
        self.floor = max((2 * i.degree + 2 for i in intervals), default=0)
        self.released = 0
        self.tail = 0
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
        if (
            self.knots
            and not any(i.release for i in intervals)
            and (sector.rounding if sector is not None else len(self.knots) % 2 == 0)
        ):
            gap = min(np.diff([*self.knots, self.knots[0] + self.period]))
            self.rounding = sector.rounding if sector is not None else gap * 0.002
            self.breaks = unique(
                [v + d * self.rounding for v in self.knots for d in (-1, 0, 1)], self.period
            )
        self.nodal = bool(self.rounding and self.intervals) if nodal is None else nodal
        if self.nodal and not (self.rounding and self.intervals):
            raise ValueError("Unsupported angular record version for these edges.")
        if self.intervals:
            if not self.knots:
                raise ValueError("Fit compact intervals to a drawing with edges.")
            cuts = [x for interval in intervals for x in interval.breaks]
            self.breaks = unique([*self.breaks, *cuts], self.period)
        self.width = self.core + (3 if self.rounding else 2) * len(self.knots)
        # All edge functions obey the same pole conditions as n >= 3.

        self.cutoff = max(orders[-1], cutoff or 0)
        if not self.knots:
            self.theta = np.arange(angles) * (self.period / angles)
            self.weights = np.full(angles, 1 / angles)
        else:
            self._rule(sector)
            if self.released:
                self.tail = edge_tail.removed(self.orders, repeat, phase, self.copies, self.cutoff)
                if tail == 0:
                    self.tail = 0
                elif tail is not None and tail != self.tail:
                    raise ValueError("Unsupported edge remainder in the recorded angular space.")
            self._fit()
        self.constraints = FieldConstraints(self.orders, self.width - self.core)
        self.phi = self.at(self.theta)
        self.project = self.phi[:, 0] * self.weights[:, None]
        self.project[:, 1:] *= 2.0
        if self.knots:
            error = np.linalg.norm(self.project.T @ self.phi[:, 0] - np.eye(self.width), np.inf)
            if not error < 2e-6:
                raise ArithmeticError(f"Unresolved angular projection ({error:.2g}).")

    def _rule(self, sector):
        angles, repeat, phase = self.minimum, self.repeat, self.phase
        self.theta, self.weights = quadrature(
            (*self.breaks, self.breaks[0] + self.period), self.cutoff, angles, self.floor
        )
        pair = None
        mixing = np.eye(self.width - self.core)
        if sector is not None:
            copies = sector.repeat // repeat
            self.theta = np.concatenate([sector.theta + i * sector.period for i in range(copies)])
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

        self.mixing = mixing
        self.pair = pair
        self.copies = sector.repeat // repeat if sector is not None else 1
        self.released = sum(i.traces for i in self.intervals)
        if pair is not None:
            self.released = self.released // self.copies * pair.shape[1]

    def _fit(self):
        orders = self.orders
        theta = self.theta % self.period if self.tail else self.theta
        x = harmonics.basis(orders, theta)[:, 0]
        a = self._columns(theta)[:, 0]
        self.width = self.core + a.shape[1]
        # QR on the weighted values avoids forming normal equations for
        # closely spaced edges. The transform also applies to derivatives.
        w = np.sqrt(self.weights[:, None])
        self.low = np.linalg.lstsq(x * w, a * w, rcond=None)[0]
        q = (a - x @ self.low) * w
        if self.intervals:
            self.high = _orthogonalize(q, self.mixing.shape[1], self.released)
        else:
            self.high = _legacy_transform(q)
        self.drift = np.linalg.lstsq(x * w, q @ self.high, rcond=None)[0]

    def _columns(self, theta, side="right"):
        if self.nodal:
            raw = _nodal_jets(theta, self.knots, self.period, self.rounding, self.phase, side)
        else:
            raw = jets(
                theta,
                self.knots,
                self.period,
                self.rounding,
                side=side if self.intervals else None,
                tail=self.tail,
            )
        return self.add_intervals(theta, side, raw @ self.mixing)

    def add_intervals(self, theta, side, edge):
        """Append interior polynomials and any independent in-plane slopes."""
        if not self.intervals:
            return edge
        # Keep all in-plane slope releases last. No normal motion may
        # contain one of these columns, even after phase reduction or QR.
        patches = [i.at(theta, self.period, side=side) for i in self.intervals]
        parts = [edge]
        for fields in zip(*patches, strict=True):
            group = np.concatenate(fields, axis=-1)
            if self.pair is not None:
                shape = (*group.shape[:-1], self.copies, group.shape[-1] // self.copies)
                group = np.einsum("...ij,ik->...jk", group.reshape(shape), self.pair)
                group = group.reshape(*shape[:-2], shape[-1] * self.pair.shape[1])
            parts.append(group)
        return np.concatenate(parts, axis=-1)

    def restrain_normal(self, fixed, value=True):
        """On a cylinder slots 2 and 3 carry normal displacement and its slope."""
        if self.released:
            fixed[2::6, -self.released :] = value
            fixed[3::6, -self.released :] = value

    def record(self):
        """Inputs for reconstructing the current angular approximation."""
        return dict(
            **(
                dict(
                    version=3 if self.nodal else 2,
                    intervals=[i.record() for i in self.intervals],
                    tail=self.tail,
                )
                if self.intervals
                else {}
            ),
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
        if record.get("version", 1) not in ((2, 3) if "intervals" in record else (1,)):
            raise ValueError("Unsupported angular record version.")
        intervals = tuple(
            Interval(
                row["owner"],
                row["start"],
                row["length"],
                row["degree"],
                tuple((level, index) for level, index in row["cells"]),
                row["release"],
                row.get("shared_end", False),
            )
            for row in record.get("intervals", ())
        )
        sector = record["sector"]
        result = cls(
            record["orders"],
            record["repeat"],
            record["minimum"],
            record["knots"],
            cutoff=record["cutoff"],
            phase=record["phase"],
            owners=record["owners"],
            intervals=intervals,
            tail=record.get("tail", 0),
            nodal=record.get("version") == 3,
            sector=None if sector is None else cls.from_record(sector),
        )
        if (result.width, len(result.theta), result.rounding) != (
            record["columns"],
            record["points"],
            record["rounding"],
        ):
            raise ValueError("Angular replay changed rank, quadrature or slope transition.")
        return result

    def at(self, theta, *, side="right"):
        if side not in ("left", "right"):
            raise ValueError("Choose the left or right angular trace.")
        if self.tail:
            theta = np.asarray(theta) % self.period
        main = harmonics.basis(self.orders, theta)
        if not self.knots:
            return main
        add = (self._columns(theta, side) - main @ self.low) @ self.high
        return np.concatenate([main, add - main @ self.drift], axis=-1)

    def extend(self, orders, angles, repeat, cutoff=None, *, phase=0):
        if self.repeat % repeat:
            raise ValueError("Use a compatible angular sector.")
        if (
            self.released
            and self.repeat == repeat
            and self.phase == phase == 0
            and self.minimum == angles
            and self.orders == tuple(orders)
            and self.cutoff == max(orders[-1], cutoff or 0)
            and self.sector_record is None
        ):
            return self
        knots = [k + j * self.period for j in range(self.repeat // repeat) for k in self.knots]
        intervals = tuple(
            replace(i, start=i.start + j * self.period)
            for j in range(self.repeat // repeat)
            for i in self.intervals
        )
        sector = None
        if self.knots and self.repeat > repeat:
            sector = space(
                self.orders,
                self.repeat,
                ceil(angles * repeat / self.repeat),
                self.knots,
                cutoff=max(orders[-1], cutoff or 0),
                intervals=self.intervals,
            )
        owners = [
            dict(row, angle=row["angle"] + j * self.period)
            for j in range(self.repeat // repeat)
            for row in self.owners
        ]
        return space(
            orders,
            repeat,
            angles,
            knots,
            cutoff=cutoff,
            sector=sector,
            phase=phase,
            owners=owners,
            intervals=intervals,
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

    def alignment(self, old):
        """Map nominal coefficients into a nearby, independently pivoted frame.

        The orthogonal polar factor of the weighted overlap follows the
        physical field through permutations and sign flips. Keep the rigid
        motions and the separately constrained slope traces in their blocks.
        The residual uses the transpose map by virtual work.
        """
        if self is old or (not self.intervals and not old.intervals):
            return None

        def topology(space):
            supports = sorted(
                (i.owner, i.degree, i.cells, i.release, i.shared_end) for i in space.intervals
            )
            return (
                space.orders,
                space.repeat,
                space.phase,
                space.width,
                space.released,
                space.nodal,
                len(space.knots),
                supports,
            )

        if topology(self) != topology(old):
            raise ValueError("Enrichment topology changed across the derivative step.")
        if (
            self.knots == old.knots
            and self.intervals == old.intervals
            and np.array_equal(self.high, old.high)
        ):
            return None
        prior = old.at(self.theta)[:, 0]
        rotation = np.eye(self.width)
        split = self.width - self.released
        for start, stop in ((self.core, split), (split, self.width)):
            if start == stop:
                continue
            block = slice(start, stop)
            overlap = self.project[:, block].T @ prior[:, block]
            u, cosines, vh = np.linalg.svd(overlap, full_matrices=False)
            if cosines[-1] < 0.5:
                raise ValueError("Angular supports changed too far across the derivative step.")
            rotation[block, block] = u @ vh
        return rotation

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
                and old.nodal == self.nodal
                and old.intervals == self.intervals
                and np.array_equal(old.theta, self.theta)
            ):
                return q.copy()
            # Copy common Fourier coordinates exactly. Even a tiny
            # quadrature leakage of rigid translation into an edge column
            # can create appreciable artificial bending work.
            edges = old.at(self.theta)[:, :, old.core :]
            add = edges[:, 0].T @ self.project
            if old.released and self.released:
                # The smooth subspace is nested separately. A projection
                # roundoff must never create a forbidden normal slope.
                add[: -old.released, -self.released :] = 0
            if (old.repeat != self.repeat or old.phase != self.phase) and not self.released:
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
            x, w = self.interval_rule(a, width, minimum)
            points.append(x)
            weights.append(w * width / (TAU if individual else self.period))
        return np.concatenate(points), np.concatenate(weights)

    def interval_rule(self, start, width, minimum):
        """Integrate a mean on one physical arc, splitting every polynomial piece."""
        inner = (np.asarray(self.breaks) - start) % self.period
        inner = np.sort(inner[(inner > 1e-13) & (inner < width - 1e-13)])
        cuts = [start, *(start + inner), start + width]
        return quadrature(cuts, self.cutoff, minimum, self.floor)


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
