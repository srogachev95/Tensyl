"""Direct reference for finite rotation of one continuous land per sector.

Use the regular cylinder residual and add the change in the full section's
energy over each half land. Differentiate the radial lift at the edge before
integrating it into the land. Apply uniform pressure to the deformed
datum and its two planar caps. An offset face needs its own normal work.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import roots_legendre

from tensyl.shells.element import bond, energy
from tensyl.shells.solve.newton import iterate


def _fields(shape, phi):
    """Displacement, x, xx, theta, x-theta and theta-theta of all trial columns."""
    axial = shape[[0, 1, 2, 0, 1, 0]]
    angle = phi[:, [0, 0, 0, 1, 1, 2]]
    return np.einsum("sci,psj->pscij", axial, angle).reshape(len(phi), 18, -1)


def _operators(space, side, edge, radius):
    panel, stock = [space.at(edge, side=s) for s in ("left", "right")][::side]
    columns = np.eye(12 * space.width).reshape(-1, 12, space.width)
    columns[:, 2::6, -space.released :] = 0
    columns[:, 3::6, -space.released :] = 0
    return bond.traces(columns, panel, stock, radius).reshape(len(columns), 32).T


def _work(field, reference, section, thermal, pressure):
    force = np.empty(18)
    tangent = np.empty((18, 18))
    energy.hessian(field, reference, section, thermal, pressure, force, tangent)
    return force, tangent


@dataclass
class _Half:
    side: int
    mapping: np.ndarray
    phi: np.ndarray
    extension: np.ndarray
    weights: np.ndarray
    length: float

    def accumulate(self, q, local, reference, section, thermal, pressure, t, shape, F, K):
        M = self.mapping
        state = (M @ q).reshape(4, 8)
        value, jac, second = bond.derivatives(state, reference[0], self.length, t)
        for j, axial in enumerate(shape):
            # Only five nonlinear coordinates at this axial station.
            # Their force weights the second derivative of the map.
            r = np.zeros(5)
            T = _fields(axial, self.phi[j])
            J = jac[j] @ M
            for A, B, w in zip(T, self.extension[j], self.weights[j], strict=True):
                raw = A @ q
                g0, H0 = _work(raw, reference, section, thermal, pressure)
                field = raw.copy()
                field[1::3] += B @ value[j]
                g, H = _work(field, reference, section, thermal, pressure)
                P = A.copy()
                P[1::3] += B @ J
                r += w * (B.T @ g[1::3])
                F[local] += w * (P.T @ g - A.T @ g0)
                K[local] += w * (P.T @ H @ P - A.T @ H0 @ A)
            K[local] += M.T @ np.einsum("i,ijk->jk", r, second[j]) @ M


def _half(space, edge, radius, width, length, side, order, t, axial_weights):
    x, w = roots_legendre(order)
    split = 4 * width * t * (1 - t)
    span = np.column_stack((split, width - split))
    start = np.column_stack((0 * split, split))
    distance = start[..., None] + span[..., None] * (x + 1) / 2
    weights = axial_weights[:, None, None] * span[..., None] * w / (2 * space.period)
    mapping = _operators(space, side, edge, radius)
    phi = space.at(edge + side * distance.reshape(len(t), -1) / radius)
    extension = bond.extension(
        radius, length, width, np.repeat(t, 2 * order), distance.ravel(), side
    )
    return _Half(
        side, mapping, phi, extension.reshape(len(t), -1, 6, 5), weights.reshape(len(t), -1), length
    )


class Cylinder:
    """An experimental equilibrium in the existing real angular coordinates."""

    def __init__(self, model, case, order=8, *, loads=()):
        if (
            not model.space.released
            or len(model.regions) != 1
            or model.enrichment.details
            or case.loads
            or case.stage_inputs
            or (case.pressure and model.base.assembly.pressure_offset)
            or case.pressure_gradient
            or model.pattern_loads
        ):
            raise ValueError(
                "Use one plain sharp strip, ring loads and uniform temperature or datum pressure."
            )
        part = next(iter(model.regions.values()))
        if part.count != model.repeats:
            raise ValueError("Keep exactly one strip per sector.")
        model.base._check_case(case)
        self.model, self.case = model, case
        self.layout = model._layout(case)
        self.load = model._forces(case, loads)
        mesh = model.base._mesh
        self.mesh = mesh
        length = np.diff(mesh.nodes[:, 0])
        if np.min(length) <= 0 or not np.allclose(length, length[0], rtol=1e-12, atol=0):
            raise ValueError("Use equally spaced stations along a straight cylinder.")
        R = mesh.nodes[0, 1]
        self.ref = np.array([R, 1, 0, 0, 0, 0])
        interval = next(i for i in model.space.intervals if i.owner.endswith(":stock"))
        width = R * interval.length / 2
        xi, w = roots_legendre(mesh.quadrature)
        self.t = (xi + 1) / 2
        self.halves = [
            _half(model.space, edge, R, width, length[0], side, order, self.t, w * length[0] / 2)
            for side, edge in ((1, interval.start), (-1, interval.start + interval.length))
        ]
        self.section = part.wall.abd
        self.thermal = part.wall.thermal
        if case.delta_temperature and self.thermal is None:
            raise ValueError("The land needs thermal expansion.")
        if self.thermal is None:
            self.thermal = np.zeros(6)

    def assemble(self, q, fraction):
        band = self.layout.band
        local = q[band.indices]
        args = self.model.base._args(self.case, fraction)
        dt = fraction * self.case.delta_temperature
        F, K = self.model._projection.derivatives(local, args, dt)
        for e, row in enumerate(local):
            for half in self.halves:
                half.accumulate(
                    row,
                    e,
                    self.ref,
                    self.section,
                    self.thermal * dt,
                    np.array([fraction * self.case.pressure, 0.0]),
                    self.t,
                    self.mesh.shape[e],
                    F,
                    K,
                )
        return band.scatter(F) - fraction * self.load, K

    def solve(self, *, steps=1, tolerance=1e-8):
        base = self.model.base
        return iterate(
            self.assemble,
            case=self.case,
            geometry="nonlinear",
            steps=steps,
            max_iterations=24,
            tolerance=tolerance,
            band=self.layout.band,
            scale=np.repeat(base._scale, self.model.width),
            length=base._length,
            load_scale=max(base._load_scale(self.case), float(np.max(abs(self.load)))),
            extension_index=-6 * self.model.width,
            initial=None,
            iterative=False,
        )
