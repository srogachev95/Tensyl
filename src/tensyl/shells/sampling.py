"""One-sided shell sampling for envelopes, resolution checks and plotting."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from tensyl.core.validity import ValidityThresholds
from tensyl.shells._mesh import interpolate
from tensyl.shells.resolution import DEFAULT_THRESHOLDS, Resolution

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.lands import Region
    from tensyl.shells.loads import Case
    from tensyl.shells.prestress import LinearBuckling
    from tensyl.shells.probe import Probe
    from tensyl.shells.sensitivity import Linearization
    from tensyl.shells.solution import ShellState
    from tensyl.shells.variable import Parameter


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
        from tensyl.shells import _harmonics
        from tensyl.shells.kinematics import measures

        base = base_model(self)
        if not (base.assembly.closed or self.case.caps):
            raise ValueError("Enclosed volume requires a sealed shell or caps=True.")
        mesh = base._mesh
        q = self._local().reshape(len(mesh.indices), 12, -1)
        value = np.einsum("eqijk,ekw->eqijw", mesh.shape, q)
        phi = _harmonics.basis((0,), [0.0]) if self.model is base else self.model._phi
        # Bound temporary physical-field storage at large Fourier orders.
        block = max(1, 65536 // mesh.weights.size)
        total = 0.0
        for i in range(0, len(phi), block):
            field = _harmonics.fields(value[:, :, None], phi[i : i + block], np)
            ref = mesh.reference[:, :, None, :]
            if self.geometry == "linear":
                dv = measures(1.0e-24j * field, ref)[1].imag / 1.0e-24
            else:
                dv = measures(field, ref)[1]
            total += np.sum(mesh.weights * np.sum(dv, axis=-1))
        return float(total * (2 * np.pi / len(phi)))

    def linear_buckling(
        self,
        *,
        orders: Iterable[int],
        angles: int | None = None,
        tolerance: float = 1.0e-5,
        max_iterations: int = 1200,
        equilibrium_tolerance: float = 1.0e-5,
    ) -> LinearBuckling:
        """Scale the frozen resultants from a geometry="linear" solution.

        Include order zero and all retained harmonics. The elastic
        stiffness and pressure variation are evaluated at the reference
        geometry. Scale every action together. For fixed preload or
        evolving geometry use the prepared model's buckling() path.
        """
        from tensyl.shells.prestress import predict

        return predict(self, orders, angles, tolerance, max_iterations, equilibrium_tolerance)

    def linearize(
        self,
        probes: Mapping[str, Probe],
        *,
        wrt: Iterable[Parameter] | Parameter | None = None,
        method: Literal["auto", "adjoint", "direct"] = "auto",
    ) -> Linearization:
        """Return the fixed-station response Jacobian, one row per named probe.

        Defaults to all drawing dimensions. Add pressure, axial_force,
        extension, delta_temperature or load.i.scale when admissible.
        Pass DesignVariable instances to change the meridian or couple
        dimensions at fixed supports, orders and part fractions.
        Use on a regular branch. Check stability and scaling separately.
        """
        from tensyl.shells.sensitivity import linearize

        return linearize(self, probes, wrt=wrt, method=method)

    def joints(self, *, angles: int | None = None) -> pl.DataFrame:
        """Measure the angle in radians between the two physical normals at each joint.

        The angular samples cover one retained sector. Each row gives the
        largest gap and its azimuth in radians. Refine the equilibrium orders
        and quadrature to resolve Fourier truncation. Linear geometry uses
        the infinitesimal normal, so the gap is the normal slope difference.
        """
        import polars as pl

        from tensyl.shells._harmonics import basis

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
        phi = basis(orders, theta)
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
        from tensyl.shells.solution import ShellState, _strain
        from tensyl.walls.state import _readonly

        shell, local, theta = _sampling(self, part, samples_per_element, angles)
        base = base_model(self)
        model = self.model
        e = np.arange(shell.elements)
        u = shell._parameter(e, local)
        profile = base.assembly.at(part, u=u)
        ref, shape, _ = interpolate(shell, e, local)
        mesh = base._mesh
        local_q = self._local()[mesh.spans[part]]
        linear = self.geometry == "linear"
        section = shell.section
        land = getattr(model, "lands", {}).get(part)
        if land is not None:
            if region not in ("land", "acreage"):
                raise ValueError("Choose region='land' or 'acreage' to sample this part.")
            if region == "land":
                section = land.section
            theta = land._grid(profile.radius, model.repeats, region, len(theta))
        elif region is not None:
            raise ValueError("Choose a region only on a part with longitudinal lands.")
        dims = (*u.shape, theta.shape[-1])

        def grid(array):
            return _readonly(np.broadcast_to(array[..., None], dims))

        if base is model:
            value = np.einsum("eqijk,ek->eqij", shape, local_q)
            eta = _strain(value.reshape(-1, 3, 3), ref.reshape(-1, 4), linear)
            eta = np.broadcast_to(eta.reshape(*u.shape, 1, 6), (*dims, 6))
            displacement = np.broadcast_to(value[:, :, None, 0, :], (*dims, 3))
        else:
            from tensyl.shells import _harmonics

            value = np.einsum("eqijk,ekm->eqijm", shape, local_q)
            eta, displacement = _harmonics.response(
                value[:, :, None], ref[:, :, None, :], model.orders, theta, self.geometry
            )
        state = section.evaluate(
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
            region,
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
