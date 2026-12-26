"""One-sided shell sampling for envelopes, resolution checks and plotting."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from tensyl.shells.drawing.lands import tiled, tiles
from tensyl.shells.element import harmonics
from tensyl.shells.element.harmonics import basis
from tensyl.shells.element.kinematics import volume_moments
from tensyl.shells.element.mesh import interpolate
from tensyl.shells.results.resolution import (
    DEFAULT_THRESHOLDS,
    Resolution,
    SpacingLimits,
    strain_resolution,
)
from tensyl.shells.results.solution import ShellState, axis_strain
from tensyl.shells.system.angular import side_angles
from tensyl.wall.state import _readonly

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.drawing.lands import Region
    from tensyl.shells.drawing.loads import Case
    from tensyl.shells.results.solution import ShellState
    from tensyl.shells.system.angular import Angular


def base_model(solution: FieldQueries):
    model = solution.model
    return model.base


def sampling_grid(solution: FieldQueries, part: str, samples_per_element: int, angles: int | None):
    base = base_model(solution)
    model = solution.model
    harmonic = model is not base or getattr(model, "width", 1) > 1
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


def face_pressure(solution: FieldQueries, x: np.ndarray, ref: np.ndarray, field: np.ndarray):
    """Evaluate the same controlled pressure on the loaded face as in the potential."""
    offset = base_model(solution).assembly.pressure_offset
    case = solution.case
    if not case.pressure_gradient:
        return np.broadcast_to(case.pressure, field.shape[:-2])
    x = np.broadcast_to(x, field.shape[:-2])
    tr = ref[..., 2]
    if solution.geometry == "linear":
        return case.pressure_at(x - offset * tr)
    u = field[..., 0, :]
    station = x + u[..., 0]
    if offset:
        first = field[..., 1, :].copy()
        first[..., :2] += ref[..., 1:3]
        hoop = np.stack((np.zeros_like(u[..., 0]), -u[..., 2], ref[..., 0] + u[..., 1]), axis=-1)
        if field.shape[-2] == 6:
            hoop += field[..., 3, :]
        area = np.cross(hoop, first)
        norm = np.linalg.norm(area, axis=-1)
        pole = ref[..., 0] == 0.0
        if np.any((norm == 0) & ~pole):
            raise ArithmeticError("Normal undefined at a collapsed pressure face.")
        nx = np.where(pole, -tr, area[..., 0] / np.where(pole, 1.0, norm))
        station += offset * nx
    return case.pressure_at(station)


class FieldQueries:
    """Queries shared by an axisymmetric equilibrium and a coupled equilibrium."""

    __slots__ = ()
    if TYPE_CHECKING:

        def _local(self) -> np.ndarray: ...

        model: Any
        positive_definite: bool | None
        _q: np.ndarray
        case: Case
        geometry: Literal["linear", "nonlinear"]

    def volume_change(self) -> float:
        """Signed volume change conjugate to pressure on the sealed assembly.

        Uses the equilibrium quadrature and pressure offset. Linear geometry
        returns the first variation at the original surface. Nonlinear geometry
        includes the full finite change on the current normal.
        """
        return self._integral(moment=False)

    def first_moment_change(self) -> float:
        """Change in the integral of x over enclosed volume, in length to the fourth.

        This is conjugate to pressure_gradient about the original assembly
        origin. As for volume_change, linear geometry reports first variation.
        """
        return self._integral(moment=True)

    def _integral(self, *, moment: bool) -> float:
        base = base_model(self)
        if not (base.assembly.closed or self.case.caps):
            raise ValueError("Enclosed volume requires a sealed shell or caps=True.")
        mesh = base._mesh
        q = self._local().reshape(len(mesh.indices), 12, -1)
        value = np.einsum("eqijk,ekw->eqijw", mesh.shape, q)
        phi = harmonics.basis((0,), [0.0]) if self.model is base else self.model._phi
        weights = np.ones(1) if self.model is base else self.model.space.weights
        # Bound temporary physical-field storage at large Fourier orders.
        block = max(1, 65536 // mesh.weights.size)
        total = 0.0
        for i in range(0, len(phi), block):
            field = harmonics.fields(value[:, :, None], phi[i : i + block], np)
            ref = mesh.reference[:, :, None, :]
            x = mesh.graded_reference[:, :, None, -1] if moment else None
            linear = self.geometry == "linear"
            dv = volume_moments(1e-24j * field if linear else field, ref, x=x)[2 if moment else 1]
            if linear:
                dv = dv.imag / 1e-24
            total += np.sum(mesh.weights * (dv @ weights[i : i + block]))
        return float(total * 2 * np.pi)

    def joints(self, *, angles: int | None = None) -> pl.DataFrame:
        """Measure the angle in radians between the two physical normals at each joint.

        The angular samples cover one retained sector. Each row gives the
        largest gap and its azimuth in radians. Refine the equilibrium orders
        and quadrature to resolve Fourier truncation. Linear geometry uses
        the infinitesimal normal, so the gap is the normal slope difference.
        """
        import polars as pl

        base = base_model(self)
        m = base._mesh
        orders = getattr(self.model, "orders", (0,))
        repeats = getattr(self.model, "repeats", 1)
        minimum = 4 * max(orders) // repeats + 1
        if angles is None:
            angles = max(32, 4 * (minimum - 1)) if minimum > 1 else 1
        if type(angles) is not int or angles < minimum:
            raise ValueError(f"Use at least {minimum} angles per retained sector.")
        theta = np.arange(angles) * (2 * np.pi / (angles * repeats))
        phi = self.model.space.at(theta) if self.model.space is not None else basis(orders, theta)
        local = self._local().reshape(len(m.indices), 12, -1)
        rows = []
        names = list(m.spans)
        for left, right in zip(names[:-1], names[1:], strict=True):
            j = m.spans[right].start
            x, r, tx, tr = m.nodes[j]
            slopes = np.stack((local[j - 1, 6:], local[j, :6]))
            face = slopes @ phi[:, 0].T
            if self.geometry == "linear":
                gap = abs(face[0, 3] - face[1, 3])
            else:
                # Reconstruct the actual tangents after Fourier truncation.
                ut = slopes[0, ::2] @ phi[:, 1].T
                hoop = np.array([ut[0], ut[1] - face[0, 4], r + ut[2] + face[0, 2]]).T
                meridian = np.stack(
                    (
                        tx * (1 + face[:, 1]) - tr * face[:, 3],
                        tr * (1 + face[:, 1]) + tx * face[:, 3],
                        face[:, 5],
                    ),
                    axis=-1,
                )
                a, b = np.cross(hoop, meridian)
                if np.any(np.linalg.norm(a, axis=-1) == 0) or np.any(
                    np.linalg.norm(b, axis=-1) == 0
                ):
                    raise ArithmeticError(f"Degenerate shell surface at {left!r} / {right!r}.")
                gap = np.arctan2(np.linalg.norm(np.cross(a, b), axis=-1), np.sum(a * b, axis=-1))
            k = int(np.argmax(gap))
            rows.append((self.case.name, left, right, x, r, theta[k], gap[k], angles))
        return pl.DataFrame(
            rows,
            orient="row",
            schema={
                "case": pl.String,
                "left": pl.String,
                "right": pl.String,
                "x": pl.Float64,
                "radius": pl.Float64,
                "theta": pl.Float64,
                "normal_gap": pl.Float64,
                "angles": pl.Int64,
            },
        )

    def sample(
        self,
        part: str,
        *,
        samples_per_element: int = 4,
        angles: int | None = None,
        region: Region | None = None,
    ) -> ShellState:
        """Return (element, meridian sample, angle) states, including both sides of nodes.

        The default is one angle for order zero, otherwise at least 16 per
        shortest displacement wave on one retained sector. Angles exclude
        the duplicate endpoint. Coupled samples omit the exact pole.

        For a part with longitudinal lands, choose land or acreage. Each
        region includes both bounding lines, with at least four intervals
        per strip. angles sets the target spacing over the whole sector.
        """
        result = self._sample(part, samples_per_element, angles, region)
        assert isinstance(result, ShellState)
        return result

    def _sample(
        self,
        part: str,
        samples_per_element: int,
        angles: int | None,
        region: Region | None,
        *,
        replay: tuple[Angular, np.ndarray] | None = None,
        bisect: bool = False,
    ) -> ShellState:
        """Recover either field on the current physical grid, including one-sided cuts."""
        shell, local, theta = sampling_grid(self, part, samples_per_element, angles)
        base = base_model(self)
        model = self.model
        e = np.arange(shell.elements)
        section = shell.wall
        if shell.regions:
            sections = {"acreage": section, **{b.name: b.wall for b in shell.regions}}
            if region not in sections:
                raise ValueError(
                    f"Choose region='land' or 'acreage' or a named region from {tuple(sections)}."
                )
            section = sections[region]
            if tiled(shell):
                e, local, theta = tiles(
                    shell, model.repeats, region, local, len(theta), bisect=bisect
                )
        elif region is not None:
            raise ValueError("Choose a region only on a part with longitudinal lands.")
        elif bisect and len(theta) > 1:
            theta = np.arange(2 * len(theta)) * (np.pi / (model.repeats * len(theta)))
        u = shell._parameter(e, local)
        profile = base.assembly.at(part, u=u)
        ref, shape, _ = interpolate(shell, e, local)
        mesh = base._mesh
        space, coefficients = (
            (getattr(model, "space", None), self._local()) if replay is None else replay
        )
        local_q = coefficients[mesh.spans[part]]
        linear = self.geometry == "linear"
        if shell.regions:
            if tiled(shell):
                local_q = local_q[e]
            else:
                tag = "acreage" if region == "acreage" else "land"
                theta = shell.regions[0]._grid(
                    profile.radius, model.repeats, tag, len(theta), bisect=bisect
                )
        dims = (*u.shape, theta.shape[-1])

        def grid(array: np.ndarray):
            return _readonly(np.broadcast_to(array[..., None], dims))

        if base is model and getattr(model, "width", 1) == 1:
            value = np.einsum("eqijk,ek->eqij", shape, local_q)
            eta = axis_strain(value.reshape(-1, 3, 3), ref.reshape(-1, 4), linear)
            eta = np.broadcast_to(eta.reshape(*u.shape, 1, 6), (*dims, 6))
            displacement = np.broadcast_to(value[:, :, None, 0, :], (*dims, 3))
            pressure = grid(face_pressure(self, profile.x, ref, value))
        else:
            value = np.einsum("eqijk,ekm->eqijm", shape, local_q)
            t = theta
            assert space is not None
            if space.knots and shell.regions:
                t = side_angles(shell.regions, profile.radius[..., None], theta, region)
            eta, field = harmonics.response(
                value[:, :, None], ref[:, :, None, :], space, t, self.geometry
            )
            displacement = field[..., 0, :]
            pressure = _readonly(
                face_pressure(self, profile.x[..., None], ref[:, :, None, :], field)
            )
        state = section.evaluate(
            strain=eta[..., :3],
            curvature=eta[..., 3:],
            delta_temperature=self.case.delta_temperature,
        )
        if replay is not None:
            # A retained displacement field supplies section response only.
            return state
        evaluation: Any = getattr(self, "evaluation", None)
        if evaluation is not None:
            x0 = grid(profile.x)
            pressure = evaluation.work.at(part, x0, x0 if linear else x0 + displacement[..., 0])[
                "total"
            ]
        return ShellState(
            state.wall,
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
            pressure,
            region,
        )

    def resolution(
        self,
        *,
        samples_per_element: int = 4,
        angles: int | None = None,
        thresholds: SpacingLimits = DEFAULT_THRESHOLDS,
    ) -> tuple[Resolution, ...]:
        """Compare directional strain variation to grid spacing on each part."""
        return strain_resolution(self, samples_per_element, angles, thresholds)
