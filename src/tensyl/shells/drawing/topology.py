"""Named interfaces and oriented pressure boundaries for shells of revolution."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.core._validation import positive_number
from tensyl.geometry.meridian import meridian
from tensyl.shells.drawing.lands import Pattern

if TYPE_CHECKING:
    from typing import Protocol

    from tensyl.shells.drawing.assembly import Shell

    class _Volume(Protocol):
        @property
        def volume(self) -> float: ...


type Restraint = float | Literal["rigid", "free"]
DIRECTIONS = ("axial", "radial", "circumferential", "rotation")


@dataclass(frozen=True, slots=True, kw_only=True)
class Attachment:
    """Relative law per unit reference ring length, translation before rotation.

    Finite nonnegative stiffness is elastic. Zero releases that direction.
    A matrix replaces all four settings. Its energy is d.T K d / 2,
    with translation in the axial, radial and positive hoop directions
    and rotation about the increasing azimuth in radians.
    A pattern masks the finite law. Rigid directions remain continuous.
    """

    axial: Restraint = "rigid"
    radial: Restraint = "rigid"
    circumferential: Restraint = "rigid"
    rotation: Restraint = "rigid"
    matrix: object | None = None
    pattern: Pattern | None = None
    arcs: tuple[tuple[str, Attachment], ...] = ()

    def __post_init__(self) -> None:
        values = [getattr(self, k) for k in DIRECTIONS]
        if self.arcs:
            if values != ["rigid"] * 4 or self.pattern is not None or self.matrix is not None:
                raise ValueError("Set each arc law separately.")
            entries = tuple((name, law) for name, law in self.arcs)
            _names([name for name, _ in entries], "attachment arcs")
            for _, law in entries:
                if not isinstance(law, Attachment) or law.pattern is None or law.rigid.any():
                    raise ValueError("Give each arc a pattern and finite stiffness or releases.")
            object.__setattr__(self, "arcs", entries)
            for k in DIRECTIONS:
                object.__setattr__(self, k, "free")
            return
        if self.matrix is not None:
            if values != ["rigid"] * 4:
                raise ValueError("Choose independent stiffnesses or a matrix.")
            a = np.asarray(self.matrix, dtype=float)
            if (
                a.shape != (4, 4)
                or not np.isfinite(a).all()
                or not np.allclose(a, a.T, rtol=1e-12, atol=0)
            ):
                raise ValueError("Supply a finite symmetric 4 by 4 stiffness.")
            if np.linalg.eigvalsh(a)[0] < -1e-13 * np.linalg.norm(a):
                raise ValueError("Attachment stiffness must be positive semidefinite.")
            object.__setattr__(self, "matrix", tuple(map(tuple, a)))
        else:
            for val in values:
                if isinstance(val, str) and val in ("rigid", "free"):
                    continue
                if (
                    isinstance(val, (bool, str))
                    or not isinstance(val, (int, float, np.integer, np.floating))
                    or not np.isfinite(val)
                    or val < 0
                ):
                    raise ValueError("Use rigid, free or a nonnegative stiffness.")

        if self.pattern is not None and (
            not isinstance(self.pattern, Pattern) or not self.stiffness.any()
        ):
            raise ValueError("Supply a Pattern and finite stiffness for discrete attachments.")

    @property
    def rigid(self) -> np.ndarray:
        return np.array([self.matrix is None and getattr(self, k) == "rigid" for k in DIRECTIONS])

    def intervals(self, radius: float):
        """Validate arc lengths at the actual ring radius, including across the seam."""
        if not self.arcs:
            return (("", self),) if self.pattern else ()
        occupied = []
        for name, law in self.arcs:
            p = law.pattern
            assert p is not None
            half = float(p.aperture(radius)) / 2
            for center in p.angle + p.period * np.arange(p.count):
                for other, width in occupied:
                    if abs((other - center + np.pi) % (2 * np.pi) - np.pi) < width + half - 1e-14:
                        raise ValueError(f"Overlapping attachment arcs at {name}.")
                occupied.append((center, half))
        return self.arcs

    @property
    def stiffness(self) -> np.ndarray:
        if self.matrix is not None:
            return np.asarray(self.matrix, float)
        return np.diag(
            [
                0.0 if isinstance(v, str) else float(v)
                for v in (getattr(self, k) for k in DIRECTIONS)
            ]
        )


def _names(names: Collection[str], kind: str):
    if not names or any(not isinstance(n, str) or not n.strip() for n in names):
        raise ValueError(f"Supply named {kind}.")
    if len(set(names)) != len(names):
        raise ValueError(f"Duplicate {kind}.")


@dataclass(frozen=True, slots=True, init=False)
class Ring:
    """One physical interface. The default reference is the outermost attached end."""

    ends: tuple[str, ...]
    radius: float | None
    attachments: Mapping[str, Attachment]

    def __init__(
        self,
        *ends: str,
        radius: float | None = None,
        attachments: Mapping[str, Attachment] | None = None,
    ):
        _names(ends, "shell ends")
        laws = dict(attachments or {})
        if not laws.keys() <= set(ends) or not all(
            isinstance(v, Attachment) for v in laws.values()
        ):
            raise ValueError("Name an attached shell end for each Attachment.")
        if radius is not None:
            radius = positive_number(radius, name="radius")
        object.__setattr__(self, "ends", ends)
        object.__setattr__(self, "radius", radius)
        object.__setattr__(self, "attachments", MappingProxyType(laws))


@dataclass(frozen=True, slots=True, init=False)
class Cavity:
    """Shell faces enclosing one connected fluid region.

    Explicit seals name rings where offsets require an annular closure.
    """

    parts: tuple[str, ...]
    seals: tuple[str, ...]

    def __init__(self, *parts: str, seals: Iterable[str] = ()):
        _names(parts, "cavity faces")
        object.__setattr__(self, "parts", parts)
        object.__setattr__(self, "seals", tuple(seals))


@dataclass(frozen=True, slots=True)
class Layout:
    origins: Mapping[str, float]
    ends: Mapping[str, str]
    rings: Mapping[str, Ring]
    cuts: tuple[str, ...]
    faces: Mapping[str, Mapping[str, int]]
    volumes: Mapping[str, float]
    points: Mapping[str, tuple[float, float]] = field(repr=False)


def orient_cavity(
    name: str,
    cavity: Cavity,
    parts: Mapping[str, _Volume],
    ends: Mapping[str, str],
    points: Mapping[str, tuple[float, float]],
):
    """Follow one unbranched boundary. Complete the path along the axis."""
    at = defaultdict(list)
    for part in cavity.parts:
        if part not in parts:
            raise ValueError(f"{name}: unknown face {part}.")
        for end, s in (("start", 1), ("end", -1)):
            key = f"{part}.{end}"
            at[ends.get(key, "axis")].append((part, s, key))
    neighbours = defaultdict(list)
    required = set()
    for node, pair in at.items():
        if len(pair) != 2:
            raise ValueError(f"{name}: open or ambiguous pressure boundary at {node}.")
        (a, i, left), (b, j, right) = pair
        if not np.isclose(points[left][1], points[right][1], rtol=1e-11, atol=0):
            required.add(node)
        neighbours[a].append((b, -i * j))
        neighbours[b].append((a, -i * j))
    if not required <= set(cavity.seals) or not set(cavity.seals) <= at.keys():
        raise ValueError(f"{name}: specify annular seals at {sorted(required)}.")
    first = cavity.parts[0]
    signs = {first: 1}
    todo = [first]
    while todo:
        a = todo.pop()
        for b, s in neighbours[a]:
            v = signs[a] * s
            if b not in signs:
                signs[b] = v
                todo.append(b)
            elif signs[b] != v:
                raise ValueError(f"{name}: inconsistent face directions.")
    volume = sum(s * parts[p].volume for p, s in signs.items())
    if len(signs) != len(cavity.parts) or abs(volume) <= 0:
        raise ValueError(f"{name}: disconnected or empty pressure boundary.")
    if volume < 0:
        signs = {p: -s for p, s in signs.items()}
    return MappingProxyType(signs), abs(volume)


def _origins(
    parts: Mapping[str, Shell], links: Mapping[str, list[tuple[str, float]]]
) -> dict[str, float]:
    """Place connected meridians and check every route to a shared ring."""
    first = min(parts)
    pos = {first: 0.0}
    todo = [first]
    while todo:
        p = todo.pop()
        for q, d in links[p]:
            x = pos[p] + d
            if q not in pos:
                pos[q] = x
                todo.append(q)
            elif not np.isclose(pos[q], x, atol=1e-10, rtol=1e-11):
                raise ValueError(f"Incompatible axial placement for {q}.")
    if len(pos) != len(parts):
        raise ValueError(f"Disconnected parts: {sorted(parts.keys() - pos.keys())}.")
    xmin = min(pos.values())
    origins = {p: x - xmin for p, x in pos.items()}
    return origins


def _faces(
    cavities: Mapping[str, Cavity],
    parts: Mapping[str, Shell],
    ends: Mapping[str, str],
    points: Mapping[str, tuple[float, float]],
):
    faces = {}
    volumes = {}
    occupied = set()
    for name, cavity in cavities.items():
        if not isinstance(cavity, Cavity) or not name:
            raise ValueError("Supply named Cavity objects.")
        f, vol = orient_cavity(name, cavity, parts, ends, points)
        if occupied.intersection(f.items()):
            raise ValueError(f"{name}: pressure face already belongs to another cavity.")
        occupied.update(f.items())
        faces[name] = f
        volumes[name] = vol
    return faces, volumes


def compile_layout(
    parts: Mapping[str, Shell], rings: Mapping[str, Ring], cavities: Mapping[str, Cavity]
) -> Layout:
    _names(parts, "parts")
    if any("." in p for p in parts):
        raise ValueError("Reserve '.' for end names.")
    points = {}
    for p, shell in parts.items():
        g = meridian(shell.surface, [0, 1])
        for i, end in enumerate(("start", "end")):
            points[f"{p}.{end}"] = (float(g.x[i]), float(g.radius[i]))
    ends = {}
    links = defaultdict(list)
    resolved = {}
    for name, ring in rings.items():
        if not isinstance(ring, Ring) or not name or name in points:
            raise ValueError(f"Invalid ring name or definition: {name}.")
        for end in ring.ends:
            if end not in points or end in ends or not points[end][1]:
                raise ValueError(f"Unknown, repeated or polar end {end} on ring {name}.")
            ends[end] = name
        anchor = ring.ends[0]
        for end in ring.ends[1:]:
            for a, b in ((anchor, end), (end, anchor)):
                links[a.split(".")[0]].append((b.split(".")[0], points[a][0] - points[b][0]))
        resolved[name] = Ring(
            *ring.ends,
            attachments=ring.attachments,
            radius=ring.radius or max(points[e][1] for e in ring.ends),
        )
    for e, (_, r) in points.items():
        if r and e not in ends:
            resolved[e] = Ring(e, radius=r)
            ends[e] = e
    origins = _origins(parts, links)
    placed = {end: (x + origins[end.split(".")[0]], r) for end, (x, r) in points.items()}
    faces, volumes = _faces(cavities, parts, ends, points)
    return Layout(
        MappingProxyType(origins),
        MappingProxyType(ends),
        MappingProxyType(resolved),
        tuple(k for k, r in resolved.items() if len(r.ends) == 1),
        MappingProxyType(faces),
        MappingProxyType(volumes),
        MappingProxyType(placed),
    )


@dataclass(frozen=True, slots=True)
class Action:
    """Dead ring loading. Each amplitude is 2π times the force or couple per radian.

    With a nonzero order multiply by cos(order*theta - phase). Use
    axial=2*M/R and order=1 for a bending moment M at reference radius R.
    For a pattern, supply the total over all arcs or choose per_length
    for intensity per reference length. Use local cylindrical components.
    """

    at: str
    axial: float = 0.0
    radial: float = 0.0
    circumferential: float = 0.0
    rotation: float = 0.0
    order: int = 0
    phase: float = 0.0
    pattern: Pattern | None = None
    measure: Literal["total", "per_length"] = "total"

    def __post_init__(self) -> None:
        if not self.at or type(self.order) is not int or self.order < 0:
            raise ValueError("Use a named ring and a nonnegative integer order.")
        if self.measure not in ("total", "per_length"):
            raise ValueError("Use total or per_length for a ring action.")
        if self.pattern is not None and (not isinstance(self.pattern, Pattern) or self.order):
            raise ValueError("Supply a Pattern or a harmonic ring action separately.")
        if self.order == 0 and self.phase:
            raise ValueError("Order zero has no phase.")
        if not np.isfinite(
            [self.axial, self.radial, self.circumferential, self.rotation, self.phase]
        ).all():
            raise ValueError("Supply finite action amplitudes and phase.")
