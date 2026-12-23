"""Condense six physical tests on a unit cell of an integral orthogrid."""

from __future__ import annotations

import numpy as np
from scipy import sparse as sp
from scipy.linalg import qr, solve
from scipy.sparse.linalg import splu

from tensyl.periodic._plates import Axis, Plate, sym
from tensyl.walls.drawing import Orthogrid


def eliminate(constraints, rhs=None):
    """Eliminate boundary variables with rank-revealing QR.

    Periodic edges, web roots and corner traces share degrees of freedom.
    Factor only the boundary block. Check *all* rows after dropping linear
    dependencies, including the imposed displacement jump when present.
    """
    lengths = np.sqrt(np.asarray(constraints.multiply(constraints.conj()).sum(axis=1)).real.ravel())
    if np.any(lengths == 0.0):
        raise ValueError("Empty plate junction constraint.")
    C = constraints.multiply((1 / lengths)[:, None]).tocsr()
    if rhs is not None:
        rhs = rhs / lengths[:, None]
    idx = np.unique(C.indices)
    c = C[:, idx].toarray()
    _, r, i = qr(c.T, mode="economic", pivoting=True, check_finite=False)
    # Normalize the rows first. Use a problem-size scaled roundoff cutoff.
    limit = max(c.shape) * np.finfo(float).eps * abs(r[0, 0])
    rank = int(np.sum(abs(r.diagonal()) > limit))
    rows = i[:rank]
    _, _, j = qr(c[rows], mode="economic", pivoting=True, check_finite=False)
    dep, free = j[:rank], j[rank:]
    A = c[rows][:, dep]
    R = -c[rows][:, free]
    if rhs is not None:
        R = np.column_stack([R, rhs[rows]])
    sol = solve(A, R, check_finite=False)
    sol[abs(sol) < 1.0e-13] = 0
    total = C.shape[1]
    keep = np.ones(total, dtype=bool)
    keep[idx[dep]] = False
    identity = sp.eye(total, format="csc")
    Z = (
        identity
        + identity[:, idx[dep]] @ sp.csc_matrix(sol[:, : len(free)]) @ identity[:, idx[free]].T
    )[:, keep].tocsc()
    if np.max(abs((C @ Z).data), initial=0.0) > 1.0e-9:
        raise ArithmeticError("Cell constraints lost independence. Check spans and dimensions.")
    if rhs is None:
        return Z
    lift = np.zeros((total, rhs.shape[1]))
    lift[idx[dep]] = sol[:, len(free) :]
    if np.max(abs(C @ lift - rhs)) > 1.0e-9:
        raise ArithmeticError("The imposed strain is incompatible with the cell constraints.")
    return Z, lift


class OrthogridCell:
    """Three plate midsurfaces with continuous line junctions and periodic traces."""

    def __init__(
        self,
        wall: Orthogrid,
        spans: tuple[int, int, int],
        crossing: str,
        stringer_pressure_share: float | None = None,
    ):
        self.wall = wall
        self.spans = spans
        self.crossing = crossing
        self.stringer_pressure_share = stringer_pressure_share
        self.pressure_resultants = None
        self.compliance = None
        self.scale = max(wall.rings.pitch, wall.stringers.pitch, wall.web_height)
        self.side = -1 if wall.side == "inward" else 1
        self.X = wall.rings.pitch / self.scale
        self.Y = wall.stringers.pitch / self.scale
        self.h = wall.web_height / self.scale
        self.d0 = wall.skin_thickness / (2 * self.scale)
        self.area = self.X * self.Y
        X = Axis(0, self.X, spans[0])
        Y = Axis(0, self.Y, spans[1])
        D = Axis(self.d0, self.h, spans[2])
        Q = wall.material.plane_stress_stiffness() / wall.material.E
        self.plates = (
            Plate(X, Y, (0, 1, 2), wall.skin_thickness / self.scale, Q),
            Plate(X, D, (0, 2, 1), wall.stringers.width / self.scale, Q),
            Plate(Y, D, (1, 2, 0), wall.rings.width / self.scale, Q),
        )
        self.K = sp.block_diag([p.K for p in self.plates], format="csc")
        self.size = self.K.shape[0]
        self.sl = []
        start = 0
        for plate in self.plates:
            self.sl.append(slice(start, start + plate.size))
            start += plate.size
        self.eq = self.junctions()
        self.seams = self.periodic()
        # Choose the skin corner as the rigid translation gauge for phase zero.
        self.pins = sp.eye(self.size, format="csr")[np.arange(3) * (self.plates[0].size // 3)]
        self.recovery, self.abd = self.homogenize()

    def edge(self, i, k, axis, side=0, deriv=0):
        return (
            self.plates[i].edge(k, axis, side, deriv) @ sp.eye(self.size, format="csr")[self.sl[i]]
        )

    def junctions(self):
        eq = []
        for i in (1, 2):
            normal = 2 - i
            axis = self.plates[i].A
            # At the root u=u_skin-d0*grad(w); transverse skin displacement
            # and two rotation traces also agree through the rigid link.
            diff = solve(axis.B(axis.linear), axis.B(axis.linear, nu=1))
            # Collocate the tangential derivative at Greville stations.
            gradients = {
                1 - normal: sp.csr_matrix(diff) @ self.edge(0, 2, normal),
                normal: self.edge(0, 2, normal, deriv=1),
            }
            for k in (0, 1):
                eq.append(self.edge(i, k, 1) - self.edge(0, k, normal) + self.d0 * gradients[k])
            eq.append(self.edge(i, 2, 1) - self.edge(0, 2, normal))
            eq.append(self.edge(i, normal, 1, deriv=1) + self.edge(0, 2, normal, deriv=1))
        # Continuous web contact along their full height.
        for k in range(3):
            eq.append(self.edge(1, k, 0) - self.edge(2, k, 0))
        if self.crossing == "rigid":
            eq.append(self.edge(1, 1, 0, deriv=1) + self.edge(2, 0, 0, deriv=1))
        return sp.vstack(eq, format="csr")

    def periodic(self):
        edges = []
        for axis in (0, 1):
            side_ops = []
            for side in (0, 1):
                eq = []
                for i in (0, 1 + axis):
                    j = axis if i == 0 else 0
                    for k in range(3):
                        eq.append(self.edge(i, k, j, side))
                    eq.append(self.edge(i, self.plates[i].axes[2], j, side, 1))
                side_ops.append(sp.vstack(eq, format="csr"))
            edges.append(side_ops)
        return edges

    def constraints(self, phase=(0.0, 0.0), *, held=False):
        phases = [np.cos(a) if a in (0.0, np.pi, -np.pi) else np.exp(1j * a) for a in phase]
        rows = [self.eq]
        for (lo, hi), multiplier in zip(self.seams, phases, strict=True):
            rows.append(hi - multiplier * lo)
        if held:
            rows.extend([self.edge(0, 2, j) for j in (0, 1)])
        if phases == [1.0, 1.0]:
            rows.append(self.pins)
        return sp.vstack(rows, format="csr")

    def _bay_force(self, share: float):
        """Unit normal pressure less its distributed reactions on the grid.

        Integrate each edge with half its tributary fraction. The opposing
        edges then cancel first moments as well as rigid translations.
        """
        p = self.plates[0]
        x = p.A.w @ p.A.eval[0]
        y = p.B.w @ p.B.eval[0]
        x_edge = p.A.edge[:, 0, :].mean(axis=0)
        y_edge = p.B.edge[:, 0, :].mean(axis=0)
        w = (
            np.kron(x, y)
            - share * self.Y * np.kron(x, y_edge)
            - (1 - share) * self.X * np.kron(x_edge, y)
        )
        force = np.zeros(self.size)
        force[2 * len(w) : 3 * len(w)] = self.side * w
        return force

    def homogenize(self):
        """Minimize strain energy in all six unit tests with one factorization."""
        trial = np.vstack([p.trial() for p in self.plates])
        constraints = self.constraints()
        rhs = np.zeros((constraints.shape[0], 6))
        rhs[: self.eq.shape[0]] = -(self.eq @ trial)
        Z, lift = eliminate(constraints, rhs)
        macro = trial.copy()
        trial += lift
        K = sym(Z.T @ self.K @ Z)
        try:
            factor = splu(K)
            basis = trial - Z @ factor.solve(Z.T @ (self.K @ trial))
        except RuntimeError as exc:
            raise ArithmeticError("Periodic displacement problem is singular.") from exc
        forces = self.K @ basis
        error = np.linalg.norm(Z.T @ forces) / np.linalg.norm(forces)
        if not np.isfinite(error) or error > 1.0e-7:
            raise ArithmeticError(f"Unbalanced cell, relative residual {error:.3g}.")
        self.residual = float(error)
        # Physical curvature has units 1/length and is positive toward
        # +n. Depth in the patch coordinates always points into the rib.
        basis[:, 3:] *= -self.side * self.scale
        abd = basis.T @ (self.K @ basis) * (self.wall.material.E * self.scale / self.area)
        if not np.isfinite(abd).all():
            raise ArithmeticError("Non-finite periodic tangent.")
        abd = (abd + abd.T) * 0.5
        np.linalg.cholesky(abd)
        abd.setflags(write=False)
        if self.stringer_pressure_share is not None:
            f = self._bay_force(self.stringer_pressure_share)
            particular = Z @ factor.solve(Z.T @ f)
            residual = np.linalg.norm(Z.T @ (self.K @ particular - f)) / np.linalg.norm(f)
            if not np.isfinite(residual) or residual > 1e-7:
                raise ArithmeticError(f"Unbalanced bay load, relative residual {residual:.3g}.")
            macro[:, 3:] *= -self.side * self.scale
            # Subtract the smooth pressure displacement already represented
            # by the global volume work. The remaining load is conjugate
            # to the periodic fluctuation (see handbook).
            unit = self.scale / self.area
            coupling = ((basis - macro).T @ f) * unit
            coupling.setflags(write=False)
            self.pressure_resultants = coupling
            self.compliance = float(f @ particular) * unit / self.wall.material.E
            basis = np.column_stack([basis, particular / self.wall.material.E])
        basis.setflags(write=False)
        return basis, abd

    def web_loads(self):
        """Pitch-averaged axial and transverse shear forces and centroid moments."""
        rows = []
        for i in (1, 2):
            plate = self.plates[i]
            stress = plate.stress(self.recovery[self.sl[i]]) * self.wall.material.E
            z = self.side * self.scale * (plate.xy[1] - self.d0 - self.h / 2)
            weight = plate.weight * plate.t * self.scale**2 / (self.X if i == 1 else self.Y)
            axial = weight @ stress[0]
            moment = (weight * z) @ stress[0]
            shear = self.side * (weight @ stress[2])
            rows.append(np.stack([axial, moment, shear]))
        return np.vstack(rows)
