"""Jacobian actions for equilibrium and adjoints on a large Fourier space.

Apply the same constrained virtual work as the direct band. The unloaded
acreage Cholesky map acts on *both* sides, retaining symmetry even for an
eccentric, anisotropic or thermally prestressed shell.
"""

from __future__ import annotations

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg, minres

from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.solve.metric import Metric
from tensyl.shells.system import action as tangent_action


class Krylov(LinearOperator):
    """One Newton solve, retaining only the current physical field and local blocks."""

    def __init__(self, model, case, geometry, layout, applied):
        self.model = model
        self.case = case
        self.layout = layout
        self.applied = applied
        self.linear = geometry == "linear"
        self.projection = model._projection
        if layout.metric is None:
            layout.metric = Metric(model.base, case, model.orders, space=model.space)
        self.metric = layout.metric
        self.products = 0
        self._cache = None
        self._strips = None
        super().__init__(np.dtype(float), (self.metric.size,) * 2)

    def assemble(self, q, fraction):
        """Project the exact force balance, including support reactions and pole ties."""
        m = self.model.base._mesh
        raw = self.layout.expand(q)[self.layout.band.indices]
        self.args = self.model.base._args(self.case, fraction)
        self.dt = self.case.delta_temperature * fraction
        self._cache = None
        self.joint = None
        if self.linear:
            self.local = np.zeros_like(raw)
            force = self.projection.residual(self.local, self.args, self.dt, loads_only=True)
            if np.any(raw):
                force = force + self.projection.product(
                    self.local, raw, self.model.base._args(self.case, 0.0), 0.0
                )
        else:
            if m.joints:
                self.joint = m.joints.harmonic(raw, self.model._phi, self.model.space.project)
            self.local = self.joint.local if self.joint else raw
            self.raw = self.projection.residual(self.local, self.args, self.dt)
            force = self.joint.adjoint(self.raw) if self.joint else self.raw
        total = self.layout.band.scatter(force).reshape(self.metric.raw)
        return self.metric.constrain(total, keep_fixed=True).ravel() - fraction * self.applied, self

    def _prepare(self):
        """Whitened linear acreage is the identity. Cache only the strip corrections there."""
        if self.linear:
            if self._strips is None:
                self._strips = tangent_action.elastic_strips(self.projection, self.local)
        else:
            self._cache = tangent_action.prepare(self.projection, self.local, self.args, self.dt, 1)

    def _matvec(self, x):
        self.products += 1
        x = np.ravel(x)
        if self.linear and not self._strips:
            return x.copy()
        raw = self.metric.expand(x).ravel()[self.layout.band.indices]
        if self.linear:
            force = tangent_action.elastic_action(self._strips, raw)
        else:
            force = tangent_action.tangent_action(
                raw,
                self.joint,
                self.raw,
                self._cache,
                self.projection,
                self.local,
                self.args,
                self.dt,
            )
        total = self.layout.band.scatter(force).reshape(self.metric.raw)
        y = self.metric.adjoint(total)
        return x + y if self.linear else y

    def _solve(self, rhs, rtol):
        """Return independent coordinates and the relative residual in the elastic metric."""
        g = self.metric.adjoint(rhs.reshape(self.metric.raw))
        if not np.any(g):
            return np.zeros_like(rhs), 0.0
        # Paige and Saunders (1975), MINRES, handles indefinite updated
        # tangents. The unloaded elastic system is positive definite.
        scale = np.linalg.norm(g)
        unit = g / scale
        if self.linear:
            x, info = cg(self, unit, rtol=rtol, atol=0.0, maxiter=600)
        else:
            # SciPy MINRES uses the initial RHS norm in its running
            # estimate of ||A||. A high-valued stress adjoint can
            # otherwise terminate many digits before a force adjoint.
            x, info = minres(self, unit, rtol=rtol, maxiter=600)
        if info or not np.isfinite(x).all():
            raise ConvergenceError(
                f"{self.case.name!r} failed to resolve the Krylov direction (info={info})."
            )
        error = float(np.linalg.norm(self @ x - unit))
        dq = self.metric.expand(x * scale).ravel()
        dq[self.layout.band.fixed] = 0.0
        return dq, error

    def correction(self, rhs, error, tolerance):
        if not np.any(rhs):
            return np.zeros_like(rhs)
        self._prepare()
        # Avoid oversolving directions far from equilibrium. The shared
        # Newton loop always checks the physical residual and displacement.
        if self.linear:
            target = max(2.0e-14, min(1.0e-11, tolerance * 1.0e-3))
        else:
            target = min(1.0e-4, max(1.0e-10, 0.002 * error))
        dq, relative = self._solve(rhs, target)
        if not np.isfinite(relative) or relative > max(0.05, 100 * target):
            raise ConvergenceError(
                f"Unresolved Krylov direction, relative residual {relative:.3g}."
            )
        return dq

    def sensitivities(self, state, rhs):
        self.assemble(state._q, 1.0)
        self._prepare()
        results = [self._solve(v, 1.0e-13) for v in rhs.T]
        residual = max(error for _, error in results)
        if not np.isfinite(residual) or residual > 1.0e-7:
            raise ArithmeticError(
                f"Unresolved Krylov sensitivity, relative residual {residual:.3g}."
            )
        return np.column_stack([v for v, _ in results]), residual
