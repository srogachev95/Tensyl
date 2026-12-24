"""Vectorized analytical orthogrids for trade studies and optimizer populations."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from math import prod

import numpy as np
from numpy.typing import ArrayLike, NDArray

from tensyl.core.typing import FloatArray
from tensyl.walls.drawing import Orthogrid, Ribs
from tensyl.walls.state import _components

_DIMENSIONS = (
    "skin_thickness",
    "total_height",
    "stringer_width",
    "stringer_pitch",
    "ring_width",
    "ring_pitch",
)
_STIFFNESS = ("A11", "A12", "A22", "A66", "B11", "B22", "D11", "D12", "D22", "D66", "As11", "As22")
_METRICS = (*_STIFFNESS, "areal_mass")
type Columns = dict[str, NDArray]


def _nominal(wall: Orthogrid):
    return (
        wall.skin_thickness,
        wall.total_height,
        wall.stringers.width,
        wall.stringers.pitch,
        wall.rings.width,
        wall.rings.pitch,
    )


def _axis(value: ArrayLike | None, default: float, name: str) -> FloatArray:
    raw = np.asarray(default if value is None else value)
    if raw.dtype.kind not in "iuf":
        raise ValueError(f"{name} must contain real numbers.")
    axis = np.array(raw, dtype=float, copy=True)
    axis.setflags(write=False)
    return axis


def _diagnose(values: tuple[FloatArray, ...]) -> NDArray[np.object_]:
    t, h, w, p, b, q = values
    reason = np.full(t.shape, "", dtype=object)
    # Put the most actionable failure first, even if several checks fail.
    reason[b >= q] = "ring_width_must_be_below_pitch"
    reason[w >= p] = "stringer_width_must_be_below_pitch"
    reason[h <= t] = "total_height_must_exceed_skin"
    for name, x in zip(_DIMENSIONS, values, strict=True):
        reason[x <= 0] = name + "_nonpositive"
        reason[~np.isfinite(x)] = name + "_nonfinite"
    return reason


def _metrics(
    wall: Orthogrid,
    values: tuple[FloatArray, ...],
    selected: tuple[str, ...],
) -> Columns:
    """Specialize Nemeth's member energy for orthogonal blades at constant depth.

    The axial terms add EA/p, z EA/p and (EI+z² EA)/p along one axis.
    Each open blade adds GJ/(4p) to D66 because its twist is -kappa12/2.
    This replaces per-design rotations, beam objects and 8 by 8 products
    with elementwise arithmetic. Check against the general energy model.
    """
    t, h, w, p, b, q = values
    young = wall.material.E
    shear = wall.material.G
    nu = wall.material.nu
    depth = h - t
    u = w / p
    v = b / q
    out: Columns = {}
    if "areal_mass" in selected:
        if wall.material.density is None:
            out["areal_mass"] = np.full(t.shape, np.nan)
        else:
            out["areal_mass"] = wall.material.density * (t + depth * (u + v - u * v))
    if not set(selected).intersection(_STIFFNESS):
        return out
    plate = t * (young / (1.0 - nu * nu))
    bending = plate * t * t / 12.0
    z = h * (-0.5 if wall.side == "inward" else 0.5)
    r1 = young * depth * u
    r2 = young * depth * v
    inertia = z * z + depth * depth / 12.0
    # Keep the full expressions here so requesting one column does not allocate
    # a matrix for each candidate. The two directions share the skin law.
    for key in selected:
        match key:
            case "A11":
                out[key] = plate + r1
            case "A22":
                out[key] = plate + r2
            case "A12":
                out[key] = plate * nu
            case "A66":
                out[key] = shear * t
            case "B11":
                out[key] = r1 * z
            case "B22":
                out[key] = r2 * z
            case "D11":
                out[key] = bending + r1 * inertia
            case "D22":
                out[key] = bending + r2 * inertia
            case "D12":
                out[key] = bending * nu
            case "D66":
                out[key] = shear * (t**3 + depth * (u * w * w + v * b * b)) / 12.0
            case "As11" | "As22":
                out[key] = shear * (5.0 / 6.0) * t
    return out


def _matrix(data: Columns) -> FloatArray:
    matrix = np.zeros((len(data["A11"]), 6, 6), dtype=data["A11"].dtype)
    for i, j, name in (
        (0, 0, "A11"),
        (1, 1, "A22"),
        (0, 1, "A12"),
        (2, 2, "A66"),
        (0, 3, "B11"),
        (1, 4, "B22"),
        (3, 3, "D11"),
        (3, 4, "D12"),
        (4, 4, "D22"),
        (5, 5, "D66"),
    ):
        matrix[:, i, j] = matrix[:, j, i] = data[name]
    matrix[~data["valid"]] = np.nan
    return matrix


@dataclass(frozen=True, slots=True, eq=False)
class SweepResponse:
    """A shared load envelope evaluated for each design.

    Axes are design shape, load shape, then three components (11, 22, 12)
    or two rib families (stringer, ring). Diagnostics have design shape.
    """

    strain: FloatArray
    curvature: FloatArray
    moment: FloatArray
    axial_force: FloatArray
    valid: NDArray[np.bool_]
    diagnostic: NDArray[np.object_]


class OrthogridSweep:
    """Size many orthogrids without building a Python object for every wall.

    The base drawing holds the material, side and fixed dimensions. Supply
    scalar or array overrides. Paired populations have matching shapes. Use
    singleton axes to form a Cartesian product, e.g. t[:,None] and h[None,:].
    Candidate IDs are zero-based in C order. Inputs are copied once before
    broadcasting, so mesh axes need only linear storage.
    """

    __slots__ = ("_wall", "_axes", "_shape")

    def __init__(
        self,
        wall: Orthogrid,
        *,
        skin_thickness: ArrayLike | None = None,
        total_height: ArrayLike | None = None,
        stringer_width: ArrayLike | None = None,
        stringer_pitch: ArrayLike | None = None,
        ring_width: ArrayLike | None = None,
        ring_pitch: ArrayLike | None = None,
    ) -> None:
        if not isinstance(wall, Orthogrid):
            raise TypeError("Use an Orthogrid drawing as the sweep baseline.")
        self._wall = wall
        overrides = (
            skin_thickness,
            total_height,
            stringer_width,
            stringer_pitch,
            ring_width,
            ring_pitch,
        )
        base = _nominal(wall)
        axes = tuple(
            _axis(x, y, name) for x, y, name in zip(overrides, base, _DIMENSIONS, strict=True)
        )
        try:
            shape = np.broadcast_shapes(*(v.shape for v in axes))
        except ValueError as exc:
            raise ValueError(
                "Design axes must broadcast. For a grid use t[:, None] and h[None, :]."
            ) from exc
        self._shape = shape
        self._axes = tuple(np.broadcast_to(a, shape) for a in axes)

    @property
    def shape(self) -> tuple[int, ...]:
        """The original population shape before flattening to rows."""
        return self._shape

    def __len__(self) -> int:
        return prod(self.shape)

    def __repr__(self) -> str:
        return f"OrthogridSweep(shape={self.shape}, designs={len(self)}, side={self._wall.side!r})"

    def design(self, candidate: int) -> Orthogrid:
        """Reconstruct one selected drawing using the candidate ID in the output."""
        if (
            isinstance(candidate, (bool, np.bool_))
            or not isinstance(candidate, (int, np.integer))
            or not 0 <= candidate < len(self)
        ):
            raise IndexError(f"Expected a candidate ID in [0, {len(self)}).")
        t, h, w, p, b, q = (float(a.flat[candidate]) for a in self._axes)
        return Orthogrid(
            skin_thickness=t,
            total_height=h,
            stringers=Ribs(width=w, pitch=p),
            rings=Ribs(width=b, pitch=q),
            material=self._wall.material,
            side=self._wall.side,
        )

    def chunks(self, *metrics: str, size: int = 16384) -> Iterator[Columns]:
        """Yield flat column mappings with at most size candidates.

        Each batch includes ID, dimensions, valid and diagnostic. Invalid
        dimensions keep their position and a reason, with NaN metrics.
        Missing density gives NaN mass. This is a geometry screen only.
        """
        if isinstance(size, bool) or not isinstance(size, int) or size < 1:
            raise ValueError("Chunk size must be a positive integer.")
        unknown = set(metrics).difference(_METRICS)
        if unknown:
            raise ValueError(f"Unknown metrics {sorted(unknown)}. Choose from {_METRICS}.")
        selected = metrics or _METRICS
        for start in range(0, max(1, len(self)), size):
            stop = min(start + size, len(self))
            values = tuple(a.flat[start:stop] for a in self._axes)
            reason = _diagnose(values)
            valid = reason == ""
            clean = values if valid.all() else tuple(x[valid] for x in values)
            data: Columns = dict(zip(_DIMENSIONS, values, strict=True))
            data.update(candidate=np.arange(start, stop), valid=valid, diagnostic=reason)
            with np.errstate(over="raise", invalid="raise", divide="raise"):
                calculated = _metrics(self._wall, clean, selected)
            for name, array in calculated.items():
                if valid.all():
                    data[name] = array
                else:
                    column = np.full(valid.shape, np.nan)
                    column[valid] = array
                    data[name] = column
            yield data

    def columns(self, *metrics: str) -> Columns:
        """Collect the whole study as one set of 1D arrays, ready for a table."""
        return next(self.chunks(*metrics, size=max(1, len(self))))

    def solve(
        self,
        *,
        membrane_force: ArrayLike,
        moment: ArrayLike | None = None,
        curvature: ArrayLike | None = None,
        size: int = 4096,
    ) -> SweepResponse:
        """Apply each prescribed case to every design with one factor per design.

        Load axes broadcast with each other. They follow all design axes in
        the output. Choose either a moment or a curvature for the entire study.
        This screen uses the analytical section, zero temperature change and
        zero transverse shear strain. Recheck finalists with prepare().
        """
        force = _components(membrane_force, "membrane_force")
        if moment is not None and curvature is None:
            second = _components(moment, "moment")
        elif curvature is not None and moment is None:
            second = _components(curvature, "curvature")
        else:
            raise ValueError("Supply exactly one of moment or curvature.")
        force, second = np.broadcast_arrays(force, second)
        cases = prod(force.shape[:-1])
        forces = force.reshape(cases, 3)
        control = second.reshape(cases, 3)
        eta = np.full((len(self), cases, 6), np.nan)
        moments = np.full((len(self), cases, 3), np.nan)
        axial = np.full((len(self), cases, 2), np.nan)
        valid = np.empty(len(self), dtype=bool)
        reasons = np.empty(len(self), dtype=object)
        for data in self.chunks(*_STIFFNESS, size=size):
            ids = data["candidate"]
            valid[ids] = data["valid"]
            reasons[ids] = data["diagnostic"]
            take = data["valid"]
            ids = ids[take]
            if ids.size == 0:
                continue
            C = _matrix(data)[take]
            if moment is not None:
                loads = np.concatenate((forces, control), axis=1)
                rhs = np.broadcast_to(loads.T, (ids.size, 6, cases))
                eta[ids] = np.linalg.solve(C, rhs).swapaxes(-1, -2)
                moments[ids] = control
            else:
                rhs = forces.T - C[:, :3, 3:] @ control.T
                eta[ids, :, :3] = np.linalg.solve(C[:, :3, :3], rhs).swapaxes(-1, -2)
                eta[ids, :, 3:] = control
                moments[ids] = eta[ids] @ C[:, :, 3:]
            h = data["total_height"][take, None, None]
            depth = h - data["skin_thickness"][take, None, None]
            widths = np.stack((data["stringer_width"][take], data["ring_width"][take]), axis=-1)
            offset = h * (-0.5 if self._wall.side == "inward" else 0.5)
            axial[ids] = (
                self._wall.material.E
                * widths[:, None, :]
                * depth
                * (eta[ids, :, :2] + offset * eta[ids, :, 3:5])
            )
        shape = self.shape + force.shape[:-1]
        return SweepResponse(
            eta[..., :3].reshape(shape + (3,)),
            eta[..., 3:].reshape(shape + (3,)),
            moments.reshape(shape + (3,)),
            axial.reshape(shape + (2,)),
            valid.reshape(self.shape),
            reasons.reshape(self.shape),
        )
