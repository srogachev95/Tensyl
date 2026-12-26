"""A drawing runs from the inside face toward the outward normal."""

from __future__ import annotations

import re
from dataclasses import KW_ONLY, dataclass
from math import radians, sqrt

import numpy as np

from tensyl.core._validation import finite_number, optional_nonnegative_number, positive_number
from tensyl.materials import IsotropicMaterial, OrthotropicPlyMaterial

type Material = IsotropicMaterial | OrthotropicPlyMaterial
type Dimension = float | np.ndarray


def dimension(value):
    a = np.asarray(value)
    if a.dtype.kind not in "iuf":
        raise TypeError("Wall dimensions must be real numbers.")
    if not a.ndim:
        return float(a)
    a = a.astype(float, copy=True)
    a.setflags(write=False)
    return a


def _check(layer, *fields):
    if not isinstance(layer.name, str) or not layer.name.isidentifier():
        raise ValueError("Use a name with letters, numbers and underscores.")
    if hasattr(layer, "material") and not isinstance(
        layer.material, IsotropicMaterial | OrthotropicPlyMaterial
    ):
        raise TypeError("Expected an isotropic or orthotropic material.")
    if hasattr(layer, "angle"):
        object.__setattr__(layer, "angle", finite_number(layer.angle, name="angle"))
    for name in fields:
        object.__setattr__(layer, name, dimension(getattr(layer, name)))


@dataclass(frozen=True)
class Sheet:
    """A solid sheet or a single ply. Angle runs from axis 1 toward 2 in radians."""

    thickness: Dimension
    material: Material
    _: KW_ONLY
    angle: float = 0.0
    name: str = "skin"

    def __post_init__(self):
        _check(self, "thickness")


@dataclass(frozen=True)
class Rib:
    """A straight family with normal pitch and optional torsional rigidity per rib."""

    width: Dimension
    pitch: Dimension
    _: KW_ONLY
    angle: float = 0.0
    GJ: Dimension | None = None
    name: str = "rib"

    def __post_init__(self):
        _check(self, "width", "pitch")
        if self.GJ is not None:
            object.__setattr__(self, "GJ", dimension(self.GJ))


@dataclass(frozen=True, init=False)
class Grid:
    """One depth interval shared by straight ribs. Material axis 1 follows each rib."""

    height: Dimension
    material: Material
    ribs: tuple[Rib, ...]
    name: str

    def __init__(self, height, material, *ribs: Rib, name="web"):
        if not ribs or not all(isinstance(r, Rib) for r in ribs):
            raise ValueError("A grid needs at least one Rib.")
        object.__setattr__(self, "height", height)
        object.__setattr__(self, "material", material)
        object.__setattr__(self, "ribs", ribs)
        object.__setattr__(self, "name", name)
        _check(self, "height")

    @property
    def thickness(self):
        return self.height


@dataclass(frozen=True)
class Core:
    """A spacer with measured transverse shear moduli and no in-plane stiffness."""

    thickness: Dimension
    _: KW_ONLY
    G13: float
    G23: float
    density: float | None = None
    name: str = "core"

    def __post_init__(self):
        _check(self, "thickness")
        for k in ("G13", "G23"):
            object.__setattr__(self, k, positive_number(getattr(self, k), name=k))
        object.__setattr__(
            self, "density", optional_nonnegative_number(self.density, name="density")
        )

    @classmethod
    def honeycomb(cls, thickness, material: IsotropicMaterial, *, foil, cell, ribbon=1):
        """Estimate a regular doubled-ribbon core. Measure cell size across flats."""
        if ribbon not in (1, 2):
            raise ValueError("ribbon must be 1 or 2.")
        r = positive_number(foil, name="foil") * sqrt(3) / positive_number(cell, name="cell")
        along, across = sqrt(3) / 2 * r * material.G, r * material.G / sqrt(3)
        density = None if material.density is None else 8 * r * material.density / (3 * sqrt(3))
        return cls(
            thickness,
            G13=along if ribbon == 1 else across,
            G23=across if ribbon == 1 else along,
            density=density,
        )


type Layer = Sheet | Grid | Core

_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
_ANGLE = re.compile(
    r"(?P<pair>±|\+-|∓)?(?P<angle>[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))"
    r"(?:_(?P<repeat>[0-9]+))?"
)


def layup(material: Material, ply_thickness: float, notation: str) -> tuple[Sheet, ...]:
    """Expand a layup string into equal-thickness plies, bottom to top.

    Args:
        material: Material shared by all expanded plies.
        ply_thickness: Positive thickness of each ply.
        notation: Slash-separated angles in degrees, optionally enclosed in
            brackets. ``±a`` and ``+-a`` expand to +a, -a; ``∓a`` reverses
            that pair. ``0_2`` and ``0₂`` repeat an entry. A bracketed group
            may have an integer repeat count followed by ``s`` for symmetry:
            ``[0/90]2s`` repeats twice, then appends the reversed stack.

    Returns:
        Tuple of plies ordered from the negative-normal face to the positive
        face. Symmetry duplicates the middle ply; none is shared across it.

    Raises:
        ValueError: If notation is empty, malformed, nested, or unsupported,
            a repeat count is not positive, or thickness is invalid.
    """

    thickness = dimension(ply_thickness)
    text = notation.strip()
    group = re.fullmatch(r"\[([^\[\]]+)\]([0-9]*)(s?)", text)
    repetitions = 1
    symmetric = False
    if group is not None:
        text, count, suffix = group.groups()
        repetitions = int(count) if count else 1
        symmetric = suffix == "s"
    if repetitions < 1:
        raise ValueError("layup repeat counts must be positive.")
    angles: list[float] = []
    for raw in text.split("/"):
        token = re.sub(r"[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "_" + m[0].translate(_SUBSCRIPTS), raw.strip())
        match = _ANGLE.fullmatch(token)
        if match is None:
            raise ValueError(f"unsupported layup entry: {raw!r}.")
        pair, value, count = match.groups()
        if pair and value.startswith(("+", "-")):
            raise ValueError("layup paired angles need an unsigned magnitude.")
        repeat = int(count) if count else 1
        if repeat < 1:
            raise ValueError("layup repeat counts must be positive.")
        angle = float(value)
        entry = [angle] if pair is None else ([-angle, angle] if pair == "∓" else [angle, -angle])
        angles.extend(entry * repeat)
    angles *= repetitions
    if symmetric:
        angles += angles[::-1]
    return tuple(Sheet(thickness, material, angle=radians(angle)) for angle in angles)
