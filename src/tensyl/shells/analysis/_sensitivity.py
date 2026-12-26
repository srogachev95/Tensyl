"""Residual derivatives on the same constrained Fourier space as equilibrium."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from tensyl.shells.drawing.loads import Case
from tensyl.shells.element import harmonics, kernel
from tensyl.shells.results.sampling import base_model


class System:
    """Physical coordinates and pullback at a fixed equilibrium and discretization."""

    def __init__(self, state, rotation=None):
        self.rotation = rotation
        self.state = state
        self.model = state.model
        self.base = base_model(state)
        self.mesh = m = self.base._mesh
        self.coupled = self.model is not self.base
        self.dimensions = self.model.dimensions
        self.lands = getattr(self.model, "regions", {})
        self.width = self.model.width if self.coupled else 1
        self.layout = self.model._layout(state.case) if self.coupled else None
        self.band = self.layout.band if self.layout is not None else self.base._band
        self.linear = state.geometry == "linear"
        raw = state._q[self.band.indices]
        self.joint = None
        if m.joints and not self.linear:
            self.joint = (
                m.joints.harmonic(raw, self.model._phi, self.model.space.project)
                if self.coupled
                else m.joints.axis(raw)
            )
        self.physical = self.joint.local if self.joint else raw
        self.zero = np.zeros_like(raw)

    def scatter(self, local):
        if self.joint:
            local = self.joint.adjoint(local)
        vector = self.band.scatter(local)
        if self.layout:
            for kept, removed, ratio in self.layout.ties:
                vector[kept] += ratio * vector[removed]
        return vector

    def nearby(self, variable):
        """Re-evaluate operators at the nominal q. Neither trial state is equilibrated."""
        for model in (variable.minus, variable.plus):
            rotation = model.space.alignment(self.model.space) if self.coupled else None
            q = self.state.q
            if rotation is not None:
                q = (q.reshape(-1, self.width) @ rotation.T).reshape(q.shape)
            trial = System(replace(self.state, model=model, q=q), rotation)
            trial.base._check_case(trial.state.case)
            if self.state.case.delta_temperature and any(
                land.wall.thermal is None for land in trial.lands.values()
            ):
                raise ValueError("Supply land thermal expansion on both neighboring drawings.")
            yield trial

    def balance(self):
        """Unconstrained residual, with geometry-dependent load conversion."""
        case = self.state.case
        if not self.coupled:
            residual = self.forces(
                case.pressure,
                self.mesh.abd,
                case.delta_temperature * self.mesh.thermal,
                case.pressure_gradient,
            )
            residual[0] += case.axial_force / (2 * np.pi)
            residual[-6] -= case.axial_force / (2 * np.pi)
            return residual
        projection = self.model._projection
        point = self.zero if self.linear else self.physical
        force = projection.residual(point, self.base._args(case, 1.0), case.delta_temperature)
        if self.linear:
            force = force + projection.product(
                point, self.physical, self.base._args(case, 0.0), 0.0
            )
        residual = self.scatter(force) - self.model._forces(case, self.state.loads)
        if self.rotation is not None:
            residual = (residual.reshape(-1, self.width) @ self.rotation).ravel()
        return residual

    def forces(self, p, abd, thermal, gradient=0.0):
        """Partial derivative at fixed physical displacement.

        Internal work is affine in C, the thermal load and pressure.
        The linear solve evaluates applied loads at the reference and
        retains only the material tangent acting on displacement.
        """
        m = self.mesh
        if gradient:
            control = np.broadcast_to([p, gradient], (len(m.indices), 2))
            args = (m.shape, m.graded_reference, m.weights, abd, thermal, control)
        else:
            args = (
                m.shape,
                m.reference,
                m.weights,
                abd,
                thermal,
                np.full(len(m.indices), float(p)),
            )
        point = self.zero if self.linear else self.physical
        if self.coupled:
            F = harmonics.residual(point, *self.model.space.args(args), phi=self.model._phi)
        else:
            F = kernel.residual(point, *args)
        if self.linear and np.any(abd):
            F = F + self.action(
                self.physical,
                (
                    m.shape,
                    m.reference,
                    m.weights,
                    abd,
                    np.zeros_like(thermal),
                    np.zeros(len(m.indices)),
                ),
            )
        return self.scatter(F)

    def action(self, direction, args):
        """Physical element tangent times a local direction."""
        point = self.zero if self.linear else self.physical
        if self.coupled:
            return harmonics.product(
                point, direction, *self.model.space.args(args), phi=self.model._phi
            )
        return np.einsum("eij,ej->ei", kernel.derivatives(point, *args)[1], direction)

    def extension(self):
        """Lifting of the prescribed end displacement into the interior equations.

        The lifted coordinate is a cut translation. It does not occur in a
        joint constraint, so its local projection is the identity and its
        second joint variation vanishes.
        """
        prescribed = np.zeros(self.band.size)
        prescribed[-6 * self.width] = 1.0
        args = self.base._args(self.state.case, 0.0 if self.linear else 1.0)
        if self.lands:
            local = self.zero if self.linear else self.physical
            dt = 0.0 if self.linear else self.state.case.delta_temperature
            return self.scatter(
                self.model._projection.product(local, prescribed[self.band.indices], args, dt)
            )
        return self.scatter(self.action(prescribed[self.band.indices], args))

    def _strip_force(self, strip, args):
        """Vary only the contrast inside one strip, then pull through the joint."""
        span = strip.indices
        point = self.zero if self.linear else self.physical
        force = np.zeros_like(point)
        force[span] = harmonics.residual(point[span], *args)
        if self.linear and np.any(args[3]):
            stiffness = (*args[:4], np.zeros_like(args[4]), *args[5:])
            force[span] += harmonics.product(point[span], self.physical[span], *stiffness)
        return self.scatter(force)

    def _contrast(self, key, derivative):
        """Derivative of the regional correction, in addition to any full-circle work."""
        prefix, _, name = key.rpartition(".")
        dt = self.state.case.delta_temperature
        result = np.zeros(self.band.size)
        for strip in self.model._projection.strips:
            zone = f"{strip.name}.{strip.band.name}"
            if key == "delta_temperature":
                args = strip.args(1.0)
                args = (*args[:3], np.zeros_like(strip.abd), *args[4:])
            elif prefix == zone and derivative is None:
                args = strip.boundary(self.model, name, dt)
            elif derivative is not None and prefix in (strip.name, zone):
                # A full-circle acreage derivative has already been
                # included. Subtract it once over the replacement area.
                sign = 1.0 if prefix == zone else -1.0
                K = np.broadcast_to(sign * derivative.abd, strip.abd.shape)
                T = np.zeros_like(strip.thermal)
                if derivative.thermal is not None:
                    T[:] = sign * dt * derivative.thermal
                args = (*strip.args(0.0)[:3], K, T, np.zeros(len(K)), strip.phi)
            else:
                continue
            result += self._strip_force(strip, args)
        return result

    def partial(self, key, derivative):
        """Assemble one column of R_x with the free coordinates held fixed."""
        m = self.mesh
        case = self.state.case
        if self.lands and key.rpartition(".")[0] not in m.spans and key in self.dimensions:
            return self._contrast(key, derivative)
        p = 0.0
        K = np.zeros_like(m.abd)
        T = np.zeros_like(m.thermal)
        if derivative is not None:
            part = key.rpartition(".")[0]
            span = m.spans[part]
            K[span] = derivative.abd
            if derivative.thermal is not None:
                T[span] = case.delta_temperature * derivative.thermal
        elif key == "pressure_gradient":
            return self.forces(0.0, K, T, 1.0)
        elif key == "pressure":
            p = 1.0
        elif key == "delta_temperature":
            T = m.thermal
        elif key == "axial_force":
            rhs = np.zeros(self.band.size)
            rhs[0] = 1.0 / (2 * np.pi)
            rhs[-6 * self.width] = -rhs[0]
            return rhs
        elif key == "extension":
            return self.extension()
        elif key.startswith("load."):
            i = int(key.split(".")[1])
            # Scale only this reference load. Retain the restraints on
            # the pressure caps and remove any other axial load pair.
            return -self.model._forces(Case(name="unit", caps=case.caps), [self.state.loads[i]])
        else:
            raise ValueError(f"Unknown input {key!r}.")
        result = self.forces(p, K, T)
        if self.lands and (derivative is not None or key == "delta_temperature"):
            result += self._contrast(key, derivative)
        return result

    def keys(self):
        """Inputs that have a smooth local parameter at this equilibrium."""
        result = self.dimensions.copy()
        case = self.state.case
        for name in (
            "pressure",
            "pressure_gradient",
            "axial_force",
            "extension",
            "delta_temperature",
        ):
            if name == "delta_temperature" and any(
                land.wall.thermal is None for land in self.lands.values()
            ):
                continue
            try:
                trial = replace(case, **{name: 1.0})
                self.base._check_case(trial)
                if name == "axial_force" and self.coupled and 1 in self.model.orders:
                    self.model._layout(trial)
            except ValueError:
                continue
            result[name] = getattr(case, name)
        if self.coupled:
            for i in range(len(self.state.loads)):
                result[f"load.{i}.scale"] = 1.0
        return result
