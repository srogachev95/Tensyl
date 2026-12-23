"""One-sided shell sampling for envelopes, resolution checks and plotting."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from tensyl.core.validity import ValidityThresholds
from tensyl.shells._mesh import interpolate
from tensyl.shells.kinematics import measures
from tensyl.shells.resolution import DEFAULT_THRESHOLDS, Resolution

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.loads import Case
    from tensyl.shells.solution import ShellState


def base_model(solution):
    model = solution.model
    return getattr(model, "base", model)


def _sampling(solution, part, samples_per_element, angles):
    base = base_model(solution)
    model = solution.model
    harmonic = model is not base
    shell = base.assembly.parts[part]
    if type(samples_per_element) is not int or samples_per_element < 3:
        raise ValueError("Use at least three samples per element to resolve curvature.")
    min_angles = 4 * model.orders[-1] // model.repeats + 1 if harmonic else 1
    if angles is None:
        angles = max(32, 4 * (min_angles - 1)) if harmonic else 1
    if type(angles) is not int or angles < min_angles:
        raise ValueError(f"Use at least {min_angles} angles per retained sector.")
    period = 2 * np.pi / model.repeats if harmonic else 2 * np.pi
    theta = np.arange(angles) * period / angles
    n = shell.elements
    local = np.tile(np.linspace(0.0, 1.0, samples_per_element), (n, 1))
    if harmonic:
        # Exact poles do not have an unambiguous material meridian. Use
        # a half sample interval and expose those coordinates in the result.
        ends = base.assembly.at(part, u=[0.0, 1.0])
        if ends.radius[0] == 0:
            local[0, 0] = 0.5 / (samples_per_element - 1)
        if ends.radius[1] == 0:
            local[-1, -1] = 1.0 - 0.5 / (samples_per_element - 1)
    return shell, local, theta


class FieldQueries:
    """Queries shared by an axisymmetric equilibrium and a coupled equilibrium."""

    __slots__ = ()
    if TYPE_CHECKING:
        model: Any
        positive_definite: bool
        _q: np.ndarray
        case: Case
        geometry: Literal["linear", "nonlinear"]

    def sample(
        self, part: str, *, samples_per_element: int = 4, angles: int | None = None
    ) -> ShellState:
        """Return (element, meridian sample, angle) states, including both sides of nodes.

        The default is one angle for order zero, otherwise at least 16 per
        shortest displacement wave on one retained sector. Angles exclude
        the duplicate endpoint. Coupled samples omit the exact pole.
        """
        from tensyl.shells.solution import ShellState, _strain
        from tensyl.walls.state import _readonly

        shell, local, theta = _sampling(self, part, samples_per_element, angles)
        base = base_model(self)
        model = self.model
        e = np.arange(shell.elements)
        u = (e[:, None] + local) / shell.elements
        profile = base.assembly.at(part, u=u)
        ref, shape, _ = interpolate(shell, e, local)
        mesh = base._mesh
        indices = mesh.indices[mesh.spans[part]]
        q = self._q
        linear = self.geometry == "linear"
        dims = (*u.shape, len(theta))

        def grid(array):
            return _readonly(np.broadcast_to(array[..., None], dims))

        if base is model:
            value = np.einsum("eqijk,ek->eqij", shape, q[indices])
            eta = _strain(value.reshape(-1, 3, 3), ref.reshape(-1, 4), linear)
            eta = np.broadcast_to(eta.reshape(*u.shape, 1, 6), (*dims, 6))
            displacement = np.broadcast_to(value[:, :, None, 0, :], (*dims, 3))
        else:
            from tensyl.shells import _harmonics

            value = np.einsum("eqijk,ekm->eqijm", shape, q.reshape(-1, model.width)[indices])
            phi = _harmonics.basis(model.orders, theta)
            field = _harmonics.fields(value[:, :, None], phi, np)
            reference = ref[:, :, None, :]
            if linear:
                eta = measures(1.0e-24j * field, reference)[0].imag / 1.0e-24
            else:
                eta = measures(field, reference)[0]
            displacement = field[..., 0, :]
        state = shell.section.evaluate(
            strain=eta[..., :3],
            curvature=eta[..., 3:],
            delta_temperature=self.case.delta_temperature,
        )
        return ShellState(
            state.section,
            state.strain,
            state.curvature,
            state.membrane_force,
            state.moment,
            state.delta_temperature,
            part,
            grid(u),
            grid(profile.x),
            grid(profile.radius),
            _readonly(displacement),
            _readonly(np.broadcast_to(theta, dims)),
        )

    def resolution(
        self,
        *,
        samples_per_element: int = 4,
        angles: int | None = None,
        thresholds: ValidityThresholds = DEFAULT_THRESHOLDS,
    ) -> tuple[Resolution, ...]:
        """Compare directional strain variation to grid spacing on each part."""
        from tensyl.shells.resolution import strain_resolution

        return strain_resolution(self, samples_per_element, angles, thresholds)

    def strength(
        self,
        *,
        samples_per_element: int = 4,
        angles: int | None = None,
        axes: Literal["wall", "material"] = "wall",
        thresholds: ValidityThresholds = DEFAULT_THRESHOLDS,
    ) -> pl.DataFrame:
        """Sample member, skin and resultant extremes in one equilibrated case."""
        from tensyl.shells.strength import strength

        return strength(
            self,
            samples_per_element=samples_per_element,
            angles=angles,
            axes=axes,
            thresholds=thresholds,
        )
