"""Stiffness and load resultants in wall axes 11, 22 and engineering 12."""

import numpy as np

from tensyl.core._validation import optional_nonnegative_number, positive_number


def readonly(a):
    a.setflags(write=False)
    return a


def _array(values, shape, name):
    if values is None and name != "abd":
        return None
    a = np.asarray(values)
    if a.shape != shape or a.dtype.kind not in "iuf" or not np.isfinite(a).all():
        raise ValueError(f"{name} must contain finite real values of shape {shape}.")
    if name in ("shear", "pitch") and (a < 0).any():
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
