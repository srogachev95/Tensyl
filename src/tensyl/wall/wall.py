"""Integrate the same strips for stiffness, expansion and stress recovery."""

from collections import Counter
from copy import copy
from dataclasses import dataclass, replace
from functools import cached_property
from math import cos, pi, sin, sqrt
from types import MappingProxyType
from typing import NamedTuple

import numpy as np

from tensyl.materials import IsotropicMaterial

from .layers import Core, Dimension, Grid, Layer, Rib, Sheet, dimension
from .section import Section, readonly


def _direction(a):
    c, s = cos(a), sin(a)
    return (0.0 if abs(c) < 1e-15 else c, 0.0 if abs(s) < 1e-15 else s)


@dataclass(frozen=True)
class Strip:
    """A solid law over one layer, weighted by the fraction it occupies."""

    layer: int
    part: Sheet | Rib | Core
    lo: Dimension
    hi: Dimension
    share: Dimension
    law: np.ndarray
    alpha: np.ndarray | None
    transverse: np.ndarray
    torsion: Dimension = 0.0
    twist: np.ndarray | None = None

    @property
    def moments(self):
        a, b = self.lo, self.hi
        area = self.share * (b - a)
        return area, area * (a + b) / 2, area * (a * a + a * b + b * b) / 3, self.torsion

    @cached_property
    def basis(self):
        q = np.zeros((4, 6, 6))
        q[0, :3, :3] = q[1, :3, 3:] = q[1, 3:, :3] = q[2, 3:, 3:] = self.law
        if self.twist is not None:
            q[3, 3:, 3:] = np.outer(self.twist, self.twist)
        return readonly(q)


def _strips(i, layer, lo, hi):
    if isinstance(layer, Core):
        yield Strip(
            i, layer, lo, hi, 1.0, np.zeros((3, 3)), np.zeros(3), np.diag([layer.G13, layer.G23])
        )
        return
    m = layer.material
    isotropic = isinstance(m, IsotropicMaterial)
    if isinstance(layer, Sheet):
        c, s = _direction(layer.angle)
        if isotropic:
            law, shear = m.plane_stress_stiffness(), m.G * np.eye(2)
            a = b = m.alpha
        else:
            law = m.transformed_reduced_stiffness(layer.angle)
            shear = m.transformed_shear_stiffness(layer.angle)
            a, b = m.alpha1, m.alpha2
        alpha = (
            None
            if a is None or b is None
            else np.array([a * c * c + b * s * s, a * s * s + b * c * c, 2 * (a - b) * c * s])
        )
        yield Strip(i, layer, lo, hi, 1.0, law, alpha, shear)
        return
    E, G, a = (m.E, m.G, m.alpha) if isotropic else (m.E1, m.G12, m.alpha1)
    alpha = None if a is None else np.array([a, a, 0.0])
    for rib in layer.ribs:
        c, s = _direction(rib.angle)
        axis = [c * c, s * s, c * s]
        twist = np.array([c * s, -c * s, (s * s - c * c) / 2])
        GJ = rib.GJ
        if GJ is None:
            width = rib.width
            GJ = G * layer.height * (width * width * width) / 3
        yield Strip(
            i,
            rib,
            lo,
            hi,
            np.divide(rib.width, rib.pitch),
            E * np.outer(axis, axis),
            alpha,
            G * np.outer([c, s], [c, s]),
            np.divide(GJ, rib.pitch),
            twist,
        )


def _parts(layers):
    for layer in layers:
        yield layer, ("height",) if isinstance(layer, Grid) else ("thickness",)
        if isinstance(layer, Grid):
            for rib in layer.ribs:
                yield rib, ("width", "pitch") if rib.GJ is None else ("width", "pitch", "GJ")


def _names(layers):
    counts = Counter(p.name for p, _ in _parts(layers))
    used = Counter()
    for p, fields in _parts(layers):
        used[p.name] += 1
        key = p.name if counts[p.name] == 1 else f"{p.name}_{used[p.name]}"
        yield p, {f: f"{key}_{f}" for f in fields}


class WallDerivative(NamedTuple):
    abd: np.ndarray
    areal_mass: float | None
    thermal: np.ndarray | None
    faces: np.ndarray


class Wall(Section):
    """Stack sheets, grids and shear cores from inside to outside.

    The default datum bisects the continuous skin. Positive offset moves
    the whole drawing outward relative to the shell reference surface.
    """

    layers: tuple[Layer, ...]
    datum: str
    offset: float | np.ndarray

    def __init__(self, *layers: Layer, datum="skin", offset=0.0):
        if not layers or not all(isinstance(k, Sheet | Grid | Core) for k in layers):
            raise ValueError("Draw at least one Sheet, Grid or Core.")
        sheets = [i for i, k in enumerate(layers) if isinstance(k, Sheet)]
        if datum == "skin":
            if not sheets or sheets[-1] - sheets[0] + 1 != len(sheets):
                raise ValueError("The skin needs contiguous sheets. Choose inner, middle or outer.")
        elif datum not in ("inner", "middle", "outer"):
            raise ValueError("Choose skin, inner, middle or outer.")
        self.__dict__.update(layers=layers, datum=datum, offset=dimension(offset))
        dims = {}
        for p, fields in _names(layers):
            for field, key in fields.items():
                if key in dims:
                    raise ValueError(f"Duplicate dimension {key}. Rename one layer or rib.")
                dims[key] = getattr(p, field)
        dims["offset"] = self.offset
        shape = np.broadcast_shapes(*(np.shape(v) for v in dims.values()))
        self.__dict__.update(shape=shape, _dimensions=MappingProxyType(dims))
        if not shape:
            for reason, bad in self._issues():
                if bad:
                    raise ValueError(reason)

    def _issues(self):
        for key, value in self.dimensions.items():
            yield key + "_nonfinite", ~np.isfinite(value)
            if key.endswith("_GJ"):
                yield key + "_negative", value < 0
            elif key != "offset":
                yield key + "_nonpositive", value <= 0
        for p, fields in _names(self.layers):
            if isinstance(p, Rib):
                yield fields["width"] + "_not_below_pitch", p.width >= p.pitch

    @cached_property
    def valid(self):
        good = np.ones(self.shape, dtype=bool)
        for _, bad in self._issues():
            good &= np.logical_not(bad)
        return readonly(good)

    @cached_property
    def diagnostic(self):
        reason = np.full(self.shape, "", dtype=object)
        if self.valid.all():
            return readonly(reason)
        for key, bad in self._issues():
            reason[(reason == "") & bad] = key
        return readonly(reason)

    def _result(self, value):
        if not self.shape:
            return value
        result = np.broadcast_to(value, self.shape)
        if not self.valid.all():
            result = np.where(self.valid, result, np.nan)
        return readonly(result)

    def _rebuild(self, dims, *, complex_step=False):
        names = iter(_names(self.layers))

        def values():
            _, fields = next(names)
            return {key: dims[name] for key, name in fields.items()}

        def update(part, changes):
            if complex_step:
                clone = copy(part)
                clone.__dict__.update(changes)
                return clone
            if isinstance(part, Grid):
                return Grid(changes["height"], part.material, *changes["ribs"], name=part.name)
            return replace(part, **changes)

        stack = []
        for layer in self.layers:
            changes = values()
            if isinstance(layer, Grid):
                changes["ribs"] = tuple(update(r, values()) for r in layer.ribs)
            stack.append(update(layer, changes))
        layers = tuple(stack)
        if not complex_step:
            return Wall(*layers, datum=self.datum, offset=dims["offset"])
        trial = object.__new__(Wall)
        trial.__dict__.update(
            layers=layers,
            datum=self.datum,
            offset=dims["offset"],
            shape=dims["offset"].shape,
            valid=np.ones(dims["offset"].shape, dtype=bool),
        )
        return trial

    def take(self, ids):
        """Select flat row numbers in C order. A single integer gives a scalar wall."""
        ids = np.asarray(ids)
        if ids.dtype.kind not in "iu" or ids.ndim > 1:
            raise ValueError("Use one index or a vector of integer indices.")
        return self._rebuild(
            {
                k: np.broadcast_to(v, self.shape).flat[ids] if self.shape == () or np.ndim(v) else v
                for k, v in self.dimensions.items()
            }
        )

    def resize(self, **dims):
        """Change named dimensions while holding every other layer fixed."""
        if not dims or not dims.keys() <= self.dimensions.keys():
            raise ValueError(f"Choose at least one dimension from {tuple(self.dimensions)}.")
        return self._rebuild({**self.dimensions, **dims})

    def derivatives(self):
        """All scalar drawing slopes in one complex step through the layer moments."""
        if self.shape:
            raise ValueError("Take one wall before requesting derivatives.")
        step = 1e-24
        perturb = 1j * step * np.eye(len(self.dimensions))
        trial = self._rebuild(
            {k: v + perturb[i] for i, (k, v) in enumerate(self.dimensions.items())},
            complex_step=True,
        )

        def slope(value, i):
            if value is None:
                return None
            result = np.imag(value[i]) / step
            return readonly(result) if isinstance(result, np.ndarray) else float(result)

        return {
            key: WallDerivative(
                slope(trial.abd, i),
                slope(trial.areal_mass, i),
                slope(trial.thermal, i),
                slope(trial.faces, i),
            )
            for i, key in enumerate(self.dimensions)
        }

    @cached_property
    def height(self):
        return self._result(sum(k.thickness for k in self.layers))

    @cached_property
    def pitch(self):
        repeat = [0.0, 0.0]
        for layer in self.layers:
            if isinstance(layer, Grid):
                for rib in layer.ribs:
                    for j, q in enumerate(reversed(_direction(rib.angle))):
                        if q:
                            repeat[j] = np.maximum(repeat[j], rib.pitch / abs(q))
        if not any(isinstance(k, Grid) for k in self.layers):
            return None
        return readonly(np.stack([self._result(v) for v in repeat], axis=-1))

    @cached_property
    def faces(self):
        """Depth of each interface, starting with the innermost face."""
        z = [0.0]
        for layer in self.layers:
            z.append(z[-1] + layer.thickness)
        if self.datum == "skin":
            indices = [i for i, k in enumerate(self.layers) if isinstance(k, Sheet)]
            zero = (z[indices[0]] + z[indices[-1] + 1]) / 2
        else:
            zero = {"inner": 0.0, "middle": z[-1] / 2, "outer": z[-1]}[self.datum]
        return readonly(np.stack([self._result(v - zero + self.offset) for v in z], axis=-1))

    @cached_property
    @np.errstate(divide="ignore", invalid="ignore")
    def strips(self):
        z = self.faces
        return tuple(
            s for i, k in enumerate(self.layers) for s in _strips(i, k, z[..., i], z[..., i + 1])
        )

    @cached_property
    def _moments(self):
        return np.stack(np.broadcast_arrays(*(m for s in self.strips for m in s.moments)), axis=-1)

    @cached_property
    def abd(self):
        basis = np.concatenate([s.basis for s in self.strips])
        # One row can use a different BLAS reduction than a whole batch.
        # Contract the strip axis in the same order for every candidate.
        return readonly(np.einsum("...k,kij->...ij", self._moments, basis, optimize=False))

    @cached_property
    def thermal(self):
        if any(s.alpha is None for s in self.strips):
            return None
        loads = np.concatenate([s.basis[..., :3] @ s.alpha for s in self.strips])
        return readonly(np.einsum("...k,kj->...j", self._moments, loads, optimize=False))

    @cached_property
    @np.errstate(divide="ignore", invalid="ignore")
    def areal_mass(self):
        """Count crossings once. For three or more directions this estimates the overlap."""
        mass = 0.0
        for k in self.layers:
            rho = k.density if isinstance(k, Core) else k.material.density
            if rho is None:
                return None
            fraction = 1.0
            if isinstance(k, Grid):
                open_area = 1.0
                for r in k.ribs:
                    open_area = open_area * (1 - np.divide(r.width, r.pitch))
                fraction = 1 - open_area
            mass = mass + rho * fraction * k.thickness
        return self._result(mass)

    @cached_property
    def shear(self):
        """Directional shear stiffness from equilibrium of a long wave."""
        if not any(isinstance(k, Sheet) for k in self.layers):
            return None
        if self.shape:
            raise ValueError("Choose a scalar wall for a wave calculation.")
        points, weights = np.polynomial.legendre.leggauss(3)
        out = []
        for i, pick in ((0, [0, 2]), (1, [2, 1])):
            strain, curvature = self._wave(i)
            flow = np.zeros(2)
            force = twice_energy = 0.0
            for j, (a, b) in enumerate(zip(self.faces[:-1], self.faces[1:], strict=True)):
                group = [s for s in self.strips if s.layer == j]
                law = np.sum([s.share * s.law for s in group], axis=0)[pick]
                compliance = np.linalg.pinv(np.sum([s.share * s.transverse for s in group], axis=0))
                # Equilibrium integrates a linear stress gradient to quadratic shear.
                t = (points + 1) * (b - a) / 2
                tau = (
                    flow
                    + t[:, None] * (law @ (strain + a * curvature))
                    + t[:, None] ** 2 / 2 * (law @ curvature)
                )
                twice_energy += (b - a) / 2 * (weights @ np.sum((tau @ compliance) * tau, axis=1))
                force += (b - a) / 2 * (weights @ tau[:, i])
                flow += (b - a) * (law @ (strain + (a + b) / 2 * curvature))
            out.append(force**2 / twice_energy)
        return readonly(np.array(out))


def sandwich(inner, core, outer):
    """Place the datum at mid-depth. Each face can be one sheet or a layup."""

    def face(value):
        sheets = (value,) if isinstance(value, Sheet) else tuple(value)
        if not sheets or not all(isinstance(s, Sheet) for s in sheets):
            raise ValueError("A sandwich face needs at least one sheet.")
        return sheets

    if not isinstance(core, Core | Grid):
        raise ValueError("Use a Core or Grid between faces.")
    return Wall(*face(inner), core, *face(outer), datum="middle")


def _machined(skin, total_height, material, side, ribs):
    if side not in ("inward", "outward"):
        raise ValueError("side must be inward or outward.")
    web = Grid(np.asarray(total_height) - np.asarray(skin), material, *ribs)
    sheet = Sheet(skin, material)
    return Wall(web, sheet) if side == "inward" else Wall(sheet, web)


def orthogrid(*, skin, total_height, stringers: Rib, rings: Rib, material, side):
    """Machine two perpendicular blade families from stock of the given total height."""

    def family(r, angle, name):
        if r.angle not in (0.0, angle):
            raise ValueError("Use Grid to set rib angles.")
        return replace(r, angle=angle, name=name if r.name == "rib" else r.name)

    return _machined(
        skin,
        total_height,
        material,
        side,
        (family(stringers, 0.0, "stringer"), family(rings, pi / 2, "ring")),
    )


def isogrid(*, skin, total_height, width, side_length, material, side):
    """Machine an equilateral grid. Side length is the distance between nodes."""
    pitch = np.asarray(side_length) * sqrt(3) / 2
    return _machined(
        skin,
        total_height,
        material,
        side,
        [Rib(width, pitch, angle=a) for a in (0.0, pi / 3, -pi / 3)],
    )
