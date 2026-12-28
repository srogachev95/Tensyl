"""Complete periodic polynomial intervals in the common angular assembly.

The mean is the first coordinate, as required by the uniform end load.
Cyclic phases combine copies of the same polynomials across sectors.
There are no positive Fourier orders within a sector.
"""

from copy import copy
from dataclasses import replace

import numpy as np

from tensyl.shells.analysis.accuracy import symmetry
from tensyl.shells.analysis.coupled import bind_space
from tensyl.shells.system.angular import TAU, Angular, nodal_basis, rule
from tensyl.shells.system.compact import Fit, Interval


class Polynomial(Angular):
    # A nonzero phase retains every value trace, including the one replaced
    # by the mean in the periodic sector.
    phase_extra = 1
    complete_partition = True

    def __init__(self, arcs, repeat=1, *, sector=None, phase=0):
        if type(repeat) is not int or repeat < 1 or not arcs:
            raise ValueError("Supply a positive sector count and a complete partition.")
        if any(i.cells or i.shared_end for i in arcs):
            raise ValueError("Use complete intervals without detail cells or shared releases.")
        bounds = np.array([i.start for i in arcs] + [TAU / repeat])
        if bounds[0] != 0 or not np.allclose(
            np.diff(bounds), [i.length for i in arcs], rtol=0, atol=1e-14
        ):
            raise ValueError("Tile the sector from zero without gaps or overlaps.")
        super().__init__((0,), repeat, 1, bounds[:-1], intervals=arcs, sector=sector, phase=phase)

    def _rule(self, sector):
        # The physical partition supplies the breaks, without rounded edge functions.
        self.rounding = 0.0
        self.breaks = self.knots
        self.width = self.core + 2 * len(self.knots)
        self.nodal = True
        super()._rule(sector)
        if sector is None:
            # A high degree in the clear panel need not increase integration
            # on the stock. Preserve the original quartic rule on each arc.
            nodes, weights = [], []
            for arc in self.intervals:
                x, w = rule(max(12, 2 * arc.degree + 2))
                nodes.append(arc.start + (1 + x) * arc.length / 2)
                weights.append(w * arc.length / (2 * self.period))
            self.theta, self.weights = np.concatenate(nodes), np.concatenate(weights)
        if not self.phase:
            # The sum of all nodal value columns is the separately retained mean.
            self.mixing = self.mixing[:, 1:]

    def _columns(self, theta, side="right"):
        traces = nodal_basis(theta, self.knots, self.period, side)
        return self.add_intervals(theta, side, np.concatenate(traces, axis=-1) @ self.mixing)

    def record(self):
        return dict(super().record(), version="hp-prototype")

    def extend(self, orders, angles, repeat, cutoff=None, *, phase=0):
        if tuple(orders) != (0,) or repeat not in (1, self.repeat) or self.phase:
            raise ValueError("Use the same sector or its full circle with only the mean.")
        if phase and (repeat != 1 or not 0 < phase <= self.repeat // 2):
            raise ValueError("Choose an independent phase on the full circle.")
        if repeat == self.repeat and phase == 0:
            return self
        arcs = tuple(
            replace(a, start=a.start + j * self.period)
            for j in range(self.repeat)
            for a in self.intervals
        )
        return Polynomial(arcs, sector=self, phase=phase)

    def transfer(self, old, q):
        if self is old:
            return q.copy()
        if not isinstance(old, Polynomial) or self.phase or old.repeat % self.repeat:
            raise ValueError("Project a polynomial field into its unphased refinement.")
        for parent in old.intervals:
            if parent.release and not any(
                a.release
                and abs(a.start - parent.start) < 1e-13
                and abs(a.length - parent.length) < 1e-13
                for a in self.intervals
            ):
                raise ValueError("Keep the same released stock in the refinement.")
        for arc in self.intervals:
            middle = (arc.start + arc.length / 2) % old.period
            parent = old.intervals[np.searchsorted(old.knots, middle, side="right") - 1]
            if (
                parent.degree > arc.degree
                or middle - arc.length / 2 < parent.start - 1e-13
                or middle + arc.length / 2 > parent.start + parent.length + 1e-13
            ):
                raise ValueError("Transfer requires a nested refinement.")
        # On nested meshes the Gauss rule integrates this product exactly.
        transform = old.at(self.theta)[:, 0].T @ self.project
        transform[0] = 0
        transform[0, 0] = 1
        if self.released:
            transform[: old.width - old.released, -self.released :] = 0
        return q @ transform


def equilibrium(base, case, *, loads=(), **options):
    """Keep the exact constant subspace for symmetric service loads only."""
    loads = tuple(loads)
    _, actions = base.resolve(case, loads)
    if (
        base.patterned
        or symmetry(base, actions)[0]
        or base.coupled
        or (base.is_graph and (base.restraint is not None or base.width != 1))
    ):
        raise ValueError("Use an explicit angular partition for this equilibrium.")
    return base.solve(case, loads=loads, **options)


def smooth_buckling(state, degree, sectors, *, reflect=True):
    """Lift the constant preload exactly, then test every polynomial phase."""
    base = state.model
    if (
        base.is_graph
        or base.patterned
        or base.coupled
        or state.loads
        or state.geometry != "linear"
        or len(base.assembly.parts) != 1
    ):
        raise ValueError("Supply a linear mean preload on a single smooth shell.")
    model = prepare(base, (degree,), sectors=sectors, reflect=reflect)
    q = np.zeros((base._mesh.size, model.width))
    q[:, 0] = state._q
    # TrialSpace rechecks the residual in the expanded coordinates.
    lifted = replace(state, model=model, q=q.ravel(), _tangent=None, _reactions=None)
    return lifted.linear_buckling(orders=(0,), tolerance=1e-7)


def prepare(base, degrees, *, cuts=(), stock=4, sectors=1, sharp=False, reflect=False):
    """Use the drawing's meridian elements and change only the angular basis."""
    if not base.is_graph and (base.start is None or base.end is None):
        raise ValueError("Use two open cuts. Polynomial pole constraints need a separate check.")
    if len(degrees) != len(cuts) + 1 or not np.all(np.diff((0, *cuts, 1)) > 0):
        raise ValueError("Supply a degree for each ordered panel interval.")
    arcs = []
    start, repeat = 0.0, sectors
    if type(sectors) is not int or sectors < 1 or (sectors != 1 and base.patterned):
        raise ValueError("Choose artificial sectors only on a smooth drawing.")
    if sharp:
        if not base.assembly.region_map:
            raise ValueError("A slope release needs a land.")
        Fit(sharp=True).check_geometry(base)
    if base.assembly.region_map:
        (land,) = base.assembly.region_map.values()
        repeat = land.count
        radii = base._mesh.reference[..., 0]
        widths = land.aperture(radii)
        start = float(widths.flat[0])
        if np.ptp(widths) or land.angle != start / 2 or land.start or land.end != 1:
            raise ValueError("Use a full-length constant-angle land starting at azimuth zero.")
        arcs.append(Interval("land:stock", 0, start, stock, release=sharp))
    edges = start + np.asarray((0, *cuts, 1)) * (TAU / repeat - start)
    for j, p in enumerate(degrees):
        arcs.append(Interval(f"panel:{j}", edges[j], edges[j + 1] - edges[j], p))
    space = Polynomial(tuple(arcs), repeat)
    if (
        reflect
        and tuple(degrees) == tuple(reversed(degrees))
        and np.allclose(np.asarray(cuts), 1 - np.asarray(cuts)[::-1], rtol=0, atol=1e-14)
    ):
        space.reflection_angle = start / 2
    if base.is_graph:
        return type(base)(base.assembly, base.supports, base.quadrature, space=space)
    model = copy(base)
    model.enrichment = Fit(sharp=sharp, reflect=reflect)
    model.pattern_loads = ()
    bind_space(model, base, space)
    return model
