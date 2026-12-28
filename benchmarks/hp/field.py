"""Complete periodic polynomial intervals in the common angular assembly.

The mean is the first coordinate, as required by the uniform end load.
Cyclic phases combine copies of the same polynomials across sectors.
There are no positive Fourier orders within a sector.
"""

from copy import copy
from dataclasses import replace

import numpy as np

from tensyl.shells.analysis.coupled import bind_space
from tensyl.shells.system.angular import TAU, Angular, nodal_basis
from tensyl.shells.system.compact import Fit, Interval


class Polynomial(Angular):
    # A nonzero phase retains every value trace, including the one replaced
    # by the mean in the periodic sector.
    phase_extra = 1

    def __init__(self, arcs, repeat=1, *, sector=None, phase=0):
        if type(repeat) is not int or repeat < 1 or not arcs:
            raise ValueError("Supply a positive sector count and a complete partition.")
        if any(i.release or i.cells for i in arcs):
            raise ValueError("Use plain intervals with shared slopes at every bond.")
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
        return q @ transform


def prepare(base, degrees, *, cuts=(), stock=4):
    """Use the drawing's meridian elements and change only the angular basis."""
    if len(degrees) != len(cuts) + 1 or not np.all(np.diff((0, *cuts, 1)) > 0):
        raise ValueError("Supply a degree for each ordered panel interval.")
    arcs = []
    start, repeat = 0.0, 1
    if base.assembly.region_map:
        (land,) = base.assembly.region_map.values()
        repeat = land.count
        radii = base._mesh.reference[..., 0]
        widths = land.aperture(radii)
        start = float(widths.flat[0])
        if np.ptp(widths) or land.angle != start / 2 or land.start or land.end != 1:
            raise ValueError("Use a full-length constant-angle land starting at azimuth zero.")
        arcs.append(Interval("land:stock", 0, start, stock))
    edges = start + np.asarray((0, *cuts, 1)) * (TAU / repeat - start)
    for j, p in enumerate(degrees):
        arcs.append(Interval(f"panel:{j}", edges[j], edges[j + 1] - edges[j], p))
    space = Polynomial(tuple(arcs), repeat)
    if base.is_graph:
        return type(base)(base.assembly, base.supports, base.quadrature, space=space)
    model = copy(base)
    model.enrichment = Fit(sharp=False, reflect=False)
    model.pattern_loads = ()
    bind_space(model, base, space)
    return model
