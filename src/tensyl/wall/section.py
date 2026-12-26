"""Stiffness and load resultants in wall axes 11, 22 and engineering 12."""

from functools import cached_property

import numpy as np

from tensyl.core._validation import optional_nonnegative_number, positive_number

from .state import MissingFeature, SectionState, _components, _real


def readonly(a):
    a.setflags(write=False)
    return a


def _array(values, shape, name):
    if values is None and name != "abd":
        return None
    a = np.asarray(values)
    if a.shape != shape or a.dtype.kind not in "iuf" or not np.isfinite(a).all():
        raise ValueError(f"{name} must contain finite real values of shape {shape}.")
    if name == "shear" and (a <= 0).any():
        raise ValueError("Supply positive shear stiffness along each axis.")
    if name == "pitch" and (a < 0).any():
        raise ValueError(f"{name} cannot be negative.")
    return readonly(a.astype(float, copy=True))


class Section:
    """Supply a 6 by 6 stiffness when the individual layers are unknown.

    Give thermal force and moment per degree in that order. Each optional
    pair follows axes 1 and 2. Missing data stay unknown.
    """

    def __init__(self, abd, *, shear=None, areal_mass=None, thermal=None, pitch=None, height=None):
        matrix = _array(abd, (6, 6), "abd")
        if not np.allclose(matrix, matrix.T, rtol=1e-12, atol=0):
            raise ValueError("abd must be symmetric.")
        self.__dict__.update(
            abd=matrix,
            shape=(),
            shear=_array(shear, (2,), "shear"),
            thermal=_array(thermal, (6,), "thermal"),
            pitch=_array(pitch, (2,), "pitch"),
            height=None if height is None else positive_number(height, name="height"),
            areal_mass=optional_nonnegative_number(areal_mass, name="areal_mass"),
        )

    @property
    def dimensions(self):
        return self.__dict__.get("_dimensions", {})

    def resize(self, **dims):
        raise MissingFeature("Resizing requires a wall drawing.")

    def derivatives(self):
        raise MissingFeature("Derivatives require a wall drawing.")

    def __setattr__(self, key, value):
        raise AttributeError("Sections are immutable.")

    abd: np.ndarray
    shape: tuple[int, ...]
    shear: np.ndarray | None
    thermal: np.ndarray | None
    pitch: np.ndarray | None
    height: float | np.ndarray | None
    areal_mass: float | np.ndarray | None

    @property
    def A(self):
        return self.abd[..., :3, :3]

    @property
    def B(self):
        return self.abd[..., :3, 3:]

    @property
    def D(self):
        return self.abd[..., 3:, 3:]

    def evaluate(self, *, strain, curvature, delta_temperature=0.0):
        """Apply total strains and recover mechanical resultants."""
        return self._state(
            _components(strain, "strain"),
            _components(curvature, "curvature"),
            delta_temperature,
            "strain",
        )

    def solve(self, *, membrane_force, moment=None, curvature=None, delta_temperature=0.0):
        """Supply moment for free bending or prescribe curvature to recover reaction moment."""
        if (moment is None) == (curvature is None):
            raise ValueError("Supply exactly one of moment or curvature.")
        kind = "moment" if curvature is None else "curvature"
        return self._state(
            _components(membrane_force, "membrane_force"),
            _components(moment if curvature is None else curvature, kind),
            delta_temperature,
            kind,
        )

    def _state(self, first, second, temperature, kind):
        dt = _real(temperature, "delta_temperature")
        if self.thermal is None and dt.any():
            raise ValueError("Heating requires known thermal expansion.")
        cases = np.broadcast_shapes(first.shape[:-1], second.shape[:-1], dt.shape)
        shape = self.shape + cases
        x, y = (np.broadcast_to(v, shape + (3,)) for v in (first, second))
        dt = np.broadcast_to(dt, shape)
        batch = self.shape + (1,) * len(cases)
        C = self.abd.reshape(batch + (6, 6))
        thermal = np.zeros(6) if self.thermal is None else self.thermal.reshape(batch + (6,))
        offset = dt[..., None] * thermal
        if kind == "strain":
            eta = np.concatenate((x, y), axis=-1)
        elif kind == "moment":
            eta = _solve(self.abd, np.concatenate((x, y), axis=-1) + offset)
        else:
            rhs = x + offset[..., :3] - (C[..., :3, 3:] @ y[..., None])[..., 0]
            eta = np.concatenate((_solve(self.A, rhs), y), axis=-1)
        forces = (C @ eta[..., None])[..., 0] - offset
        readonly(eta)
        readonly(forces)
        return SectionState(self, eta[..., :3], eta[..., 3:], forces[..., :3], forces[..., 3:], dt)

    def _wave(self, i):
        indices = [i, 2]
        strain = np.zeros(3)
        strain[indices] = _solve(self.A[np.ix_(indices, indices)], -self.B[indices, i])
        return strain, np.eye(3)[i]

    @cached_property
    def wave_bending(self):
        """Long-wave bending stiffness along each wall axis after in-plane relaxation."""
        if self.shape:
            raise ValueError("Choose a scalar wall for a wave calculation.")
        out = []
        for i in (0, 1):
            strain, _ = self._wave(i)
            out.append(self.D[i, i] + self.B[:, i] @ strain)
        return readonly(np.array(out))


def _solve(matrix, rhs):
    n = matrix.shape[-1]
    batches = matrix.shape[:-2]
    if batches:
        valid = np.isfinite(matrix).all(axis=(-2, -1))
        if not valid.all():
            answer = np.full_like(rhs, np.nan)
            if valid.any():
                answer[valid] = _solve(matrix[valid], rhs[valid])
            return answer
    try:
        scale = np.sqrt(np.abs(matrix.diagonal(axis1=-2, axis2=-1)))
        if np.any(scale == 0) or np.any(
            np.linalg.matrix_rank(matrix / scale[..., None, :] / scale[..., :, None]) < n
        ):
            raise np.linalg.LinAlgError
        loads = rhs.reshape(*batches, -1, n).swapaxes(-1, -2)
        return np.linalg.solve(matrix, loads).swapaxes(-1, -2).reshape(rhs.shape)
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            "A singular wall cannot carry these loads. Check rib directions and sheets."
        ) from exc
