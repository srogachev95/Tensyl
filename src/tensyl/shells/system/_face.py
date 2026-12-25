"""Pressure virtual work on moving surfaces, per reference radian.

Follow the shell pressure virtual work in Abaqus Theory Guide, pressure
load stiffness. Retain the actual free-edge terms rather than assuming
symmetry. Coordinates are axial, radial and positive circumferential.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from tensyl.shells.drawing.fluids import InventoryError
from tensyl.shells.element._mesh import interpolate


def spin(x):
    return np.stack((np.zeros_like(x[..., 0]), -x[..., 2], x[..., 1]), axis=-1)


def skew(x):
    a, b, c = np.moveaxis(x, -1, 0)
    z = np.zeros_like(a)
    return np.stack([z, -c, b, c, z, -a, -b, a, z], axis=-1).reshape(*x.shape, 3)


@dataclass
class Strip:
    """One meridional quadrature rule per element, including annular seals."""

    ids: np.ndarray
    x: np.ndarray
    t: np.ndarray
    N: np.ndarray
    D: np.ndarray
    weight: np.ndarray

    def fields(self, raw, phi):
        dofs = raw[self.ids]
        q = dofs @ phi[0]
        dt = dofs @ phi[1]

        def interp(A, v):
            return np.einsum("eqij,ej->eqi", A, v)

        pos = self.x + interp(self.N, q)
        along = self.t + interp(self.D, q)
        hoop = spin(pos) + interp(self.N, dt)
        area = np.cross(hoop, along)
        return pos, along, hoop, area

    def volume(self, raw, phi):
        pos, _, _, A = self.fields(raw, phi)
        return 0.5 * np.sum(self.weight * np.sum(pos[..., 1:] * A[..., 1:], axis=-1))

    def integrate(self, raw, phi, load, sign):
        """Force, displacement derivative, angular derivative and wet volume row."""
        x, t, h, area = self.fields(raw, phi)
        p, slope = load(x[..., 0], self.x[..., 0])
        w = self.weight * sign
        B = self.N.swapaxes(-1, -2)
        unit = (B @ area[..., None])[..., 0]
        force = np.einsum("eqi,eq->ei", unit, w * p)
        angular = -skew(t) @ self.N
        derivative = skew(h) @ self.D - skew(t) @ spin(self.N.swapaxes(-1, -2)).swapaxes(-1, -2)
        K = np.einsum("eqij,eq->eij", B @ derivative, w * p)
        K += np.einsum("eqi,eqj,eq->eij", unit, self.N[..., 0, :], w * slope)
        H = np.einsum("eqij,eq->eij", B @ angular, w * p)
        row = np.einsum("eqi,eq->ei", unit, w)
        return force, K, H, row, float(np.sum(area[..., 0] * w))


class Surface:
    """Quadrature over a shell face or a linear closure joining two incident rings."""

    def __init__(self, model, name=None, *, pair=None, disk=False):
        self.disk = disk
        self.model = model
        self.name = name
        m = model._mesh
        self.g, self.w = roots_legendre(m.quadrature)
        if pair is not None:
            a, b = pair

            def index(end):
                return model.coordinates.ends[
                    model.coordinates.names.index((model.layout.ends[end], end))
                ]

            self.ids = np.r_[index(a), index(b)][None, :]
            self.points = np.array([[*model.layout.points[e], 0.0] for e in pair])
            if disk:
                self.points[0, 1] = 0.0
        else:
            self.ids = m.indices[m.spans[name]]
            self.shell = model.assembly.parts[name]
            self.points = m.nodes[np.r_[self.ids[:, 0], self.ids[-1, 6]] // 6]
        self.index = np.arange(len(self.ids))
        self.full = self._strip(self.index, 0.0, 1.0)

    def _strip(self, idx, a, b):
        a, b = np.broadcast_arrays(np.atleast_1d(a), np.atleast_1d(b))
        weight = (b - a)[:, None] * 0.5 * self.w
        v = a[:, None] + (b - a)[:, None] * 0.5 * (self.g + 1.0)
        if self.name is None:
            M = np.zeros((*v.shape, 3, 12))
            D = np.zeros_like(M)
            for k in range(3):
                M[..., k, 2 * k] = 1 - v
                M[..., k, 6 + 2 * k] = v
                D[..., k, 2 * k] = -1
                D[..., k, 6 + 2 * k] = 1
            if self.disk:
                M[..., 1:, :6] = 0.0
                D[..., 1:, :6] = 0.0
            delta = self.points[1] - self.points[0]
            x = self.points[0] + v[..., None] * delta
            return Strip(self.ids[idx], x, np.broadcast_to(delta, x.shape), M, D, weight)
        local = np.broadcast_to(v, (len(idx), len(self.g)))
        ref, shape, jac = interpolate(self.shell, idx, local)
        u = self.shell._parameter(idx, local)
        x = self.model.assembly.at(self.name, u=u).x
        zero = np.zeros_like(x)
        pos = np.stack((x, ref[..., 0], zero), axis=-1)
        t = np.stack((ref[..., 1], ref[..., 2], zero), axis=-1)
        return Strip(self.ids[idx], pos, t, shape[:, :, 0], shape[:, :, 1], weight * jac)

    def stations(self, raw, phi):
        ii = np.r_[self.ids[:, 0], self.ids[-1, 6]]
        return self.points[:, 0] + raw[ii] @ phi[0]

    def root(self, i, x, raw, phi):
        d = raw[self.ids[i]] @ phi[0]

        def distance(s):
            if self.name is None:
                return (1 - s) * (self.points[0, 0] + d[0]) + s * (self.points[1, 0] + d[6]) - x
            v = np.array([[s]])
            k = np.array([i])
            _, shape, _ = interpolate(self.shell, k, v)
            u = self.shell._parameter(k, v)
            position = self.model.assembly.at(self.name, u=u).x[0, 0]
            return float(position + shape[0, 0, 0, 0] @ d - x)

        return brentq(distance, 0, 1, xtol=1e-13)

    def split(self, raw, phi, *, level=None, direction=1, breaks=()):
        """Split every interval cut by the level or a reference profile station."""
        if level is None and not len(breaks):
            return self.full
        x = self.stations(raw, phi)
        if level is not None:
            if self.name and np.any(np.diff(x) < 0):
                raise InventoryError(
                    f"{self.name}: nonmonotone wet meridian. Check shell inversion."
                )
            if np.max(direction * (x - level)) <= 0:
                return self.full
            if np.min(direction * (x - level)) >= 0:
                return None
        else:
            x = self.points[:, 0]
        ii = []
        aa = []
        bb = []
        for i, (left, right) in enumerate(zip(x[:-1], x[1:], strict=True)):
            if level is not None:
                wet0 = direction * (left - level) < 0
                wet1 = direction * (right - level) < 0
                if not wet0 and not wet1:
                    continue
                a, b = 0.0, 1.0
                if wet0 != wet1 and left != level and right != level:
                    cut = self.root(i, level, raw, phi)
                    if wet0:
                        b = cut
                    else:
                        a = cut
                ii.append(i)
                aa.append(a)
                bb.append(b)
            else:
                cuts = [0.0, 1.0]
                for v in breaks:
                    if min(left, right) < v < max(left, right):
                        cuts.append(self.root(i, v, np.zeros_like(raw), phi))
                cuts.sort()
                ii.extend([i] * (len(cuts) - 1))
                aa.extend(cuts[:-1])
                bb.extend(cuts[1:])
        return self._strip(np.array(ii, int), aa, bb) if ii else None
