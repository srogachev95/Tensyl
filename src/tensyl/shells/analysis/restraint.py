"""Affine restraint from an installed equilibrium.

The Schur complement contains only omitted work. The retained shells,
attachments and their live face pressures remain in the isolated residual.
See the substructure derivation in theory/branched-shells.md.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

from tensyl.shells.analysis.spectrum import Spectrum
from tensyl.shells.drawing.fluids import Fill, Pressure, Profile
from tensyl.shells.drawing.loads import Edge
from tensyl.shells.system.fourier import orders_tuple
from tensyl.shells.system.spans import Partition, symmetric


def _transfer(full, model, state):
    """Carry prescribed pressures through the change of axial origin."""
    case = state.case
    first = next(iter(model.assembly.parts))
    offset = full.layout.origins[first] - model.layout.origins[first]

    def move(v):
        if isinstance(v, Fill):
            return replace(v, level=v.level - offset)
        if isinstance(v, Profile):
            return replace(v, stations=tuple(np.asarray(v.stations) - offset))
        if isinstance(v, Pressure):
            return replace(
                v, reference=v.reference - offset, head=move(v.head), profile=move(v.profile)
            )
        return v

    walls = {p: move(v) for p, v in case.walls.items() if p in model.assembly.parts}
    retained = {}
    for p in model.assembly.parts:
        if p in walls:
            continue
        value = gradient = 0.0
        for name, v in case.cavities.items():
            if name in model.layout.faces:
                retained[name] = move(v)
                continue
            sign = full.layout.faces[name].get(p)
            if not sign:
                continue
            if isinstance(v, Fill):
                raise ValueError(
                    f"{name} crosses the cut. Extract from an explicit pressure preload."
                )
            pressure = move(v) if isinstance(v, Pressure) else Pressure(pressure=v)
            if pressure.profile is not None or isinstance(pressure.head, Profile):
                raise ValueError(
                    f"{name} crosses the cut. Supply equivalent prescribed wall pressures."
                )
            value += sign * (pressure.at(0.0, 0.0) - case.ambient_pressure)
            gradient += sign * pressure.gradient
        if value or gradient:
            walls[p] = Pressure(pressure=value, gradient=gradient)
    inc = {p: v for p, v in case.increments.items() if p in model.assembly.parts}
    ends = {
        k: case.ends.get(k, "wall_only")
        for k in model.layout.cuts
        if model.layout.rings[k].ends[0].split(".")[0] in walls.keys() | inc.keys()
    }
    return replace(
        case,
        cavities=retained,
        walls=walls,
        increments=inc,
        ends=ends,
        masses={k: v for k, v in case.masses.items() if k in model.layout.rings},
    )


def _index(full, model, cuts):
    """Local-to-installed map, including private end slopes and relative motions."""
    c = full.coordinates
    d = model.coordinates
    index = np.empty(d.size, int)
    retained = []
    for local, (name, _) in zip(d.inside, model.assembly.parts.items(), strict=True):
        index[local] = c.inside[list(full.assembly.parts).index(name)]
    for pair, ids in zip(d.names, d.rows, strict=True):
        index[ids] = c.rows[c.names.index(pair)]
        if pair[0] in cuts:
            retained.extend(ids)
    return index, np.unique(retained)


def _lift(ids, width):
    return (ids[:, None] * width + np.arange(width)).ravel()


class Restraint:
    def __init__(self, state, local, cuts):
        self.reference = state
        self.model = local
        full = state.model
        self.cuts = cuts
        self.omitted = tuple(k for k in full.assembly.parts if k not in local.assembly.parts)
        self.index, self.boundary = _index(full, local, cuts)
        self.q = state.q[self.index].copy()
        self.case = _transfer(full, local, state)
        self.loads = tuple(a for a in state.loads if a.at in local.layout.rings)
        local.boundary.check(self.case)
        e = local._evaluate(self.q, self.case, local._applied(self.case, self.loads))
        self.local = type(state)(
            local, self.case, self.loads, "nonlinear", self.q, 0, 0.0, None, evaluation=e
        )
        self.source = Spectrum(state)
        self.kept = Spectrum(self.local)
        w = full.width
        f = state.evaluation.residual.reshape(-1, w)[self.index] - e.residual.reshape(-1, w)
        self.force = np.zeros_like(f)
        self.force[self.boundary] = f[self.boundary]
        scale = max(np.linalg.norm(e.work.force), np.linalg.norm(f), np.linalg.norm(e.applied), 1.0)
        if np.linalg.norm(f - self.force) > 1e-7 * scale:
            raise ValueError("Transferred pressure preload changes retained interior work.")
        self.blocks = {}
        self.matrix(0)

    def matrix(self, n=0):
        if n in self.blocks:
            return self.blocks[n]
        full = self.source.block(n)
        part = self.kept.block(n)
        w = self.model.width
        used = _lift(self.index, w)
        local = _lift(self.boundary, w)
        # Boundary slots are simple free or fixed coordinates. Pole ties are
        # wholly internal to one part and stay within its own basis.
        cf = full.T[used[local]]
        cl = part.T[local]
        if not np.array_equal(cf.getnnz(axis=1), cl.getnnz(axis=1)):
            raise ValueError("The extraction changed a cut constraint.")
        omit = np.flatnonzero(full.T[used].getnnz(axis=0) == 0)
        S = cf @ full.K @ cf.getH() - cl @ part.K @ cl.getH()
        if len(omit):
            A = full.K[omit][:, omit].tocsc()
            block = Partition((np.arange(len(omit)),), np.array([], int))
            if not symmetric(A) or not block.positive(A):
                raise ValueError(f"Omitted structure is unstable or nonsymmetric at order {n}.")
            rhs = (full.K[omit] @ cf.getH()).toarray()
            X = splu(A).solve(rhs)
            S = S - csc_matrix((cf @ full.K[:, omit]) @ X)
        r = S.tocoo()
        N = len(used)
        matrix = csc_matrix((r.data, (local[r.row], local[r.col])), shape=(N, N))
        self.blocks[n] = matrix
        return matrix

    def residual(self, q):
        return self.force.ravel() + self.matrix() @ (q - self.q).ravel()

    def validate(self, case):
        if replace(
            case,
            _balance=None,
            increments=self.case.increments,
            ends=self.case.ends,
            name=self.case.name,
        ) != self.case or any(case.ends.get(k) != v for k, v in self.case.ends.items()):
            raise ValueError("Incompatible preload. Extract a new restraint at that equilibrium.")


def extract(model, *parts, state=None, orders=()):
    if model.restraint is not None:
        raise ValueError("Extract from the complete stage.")
    orders = tuple(orders)
    if orders:
        orders = orders_tuple(orders)
    if state is None:
        if orders and (model.patterned or model.width > 1):
            model = model.fourier(sorted(set(model.orders).union(orders)))
        state = model.solve()
    if state.model is not model and state.model.coordinates is model.coordinates:
        model = state.model
    if state.model is not model or state.geometry != "nonlinear":
        raise ValueError("Extract from a nonlinear equilibrium on this preparation.")
    if model.width > 1 and not set(orders) <= set(model.orders):
        model = model.fourier(sorted(set(model.orders).union(orders)))
        state = model.solve(state.case, loads=state.loads)
    kept = model.assembly.isolate(*parts)
    cuts = tuple(
        k for k, r in kept.layout.rings.items() if set(r.ends) != set(model.layout.rings[k].ends)
    )
    if not cuts:
        raise ValueError("Select a proper subset with at least one interface.")
    supports = {k: v for k, v in model.supports.items() if k in kept.layout.rings}
    for k in kept.layout.cuts:
        supports.setdefault(k, Edge())
    options = dict(space=model.space, enrichment=model.enrichment, loads=model.pattern_loads)
    local = type(model)(kept, supports, model.quadrature, model.orders, **options)
    # The omitted structure supplies the cut restraint, including the frame.
    local.coordinates.frozen = True
    result = type(model)(
        kept, supports, model.quadrature, model.orders, local.coordinates, **options
    )
    r = Restraint(state, local, cuts)
    if model.width == 1:
        for n in orders:
            r.matrix(n)
    result.restraint = r
    return result
