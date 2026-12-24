"""Ordered, tangent-continuous chains of shells of revolution."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from types import MappingProxyType
from typing import TYPE_CHECKING, Any, Literal, overload

import numpy as np
from numpy.typing import ArrayLike

from tensyl.core._validation import finite_number
from tensyl.geometry.meridian import CircularArc, Meridian, Profile, meridian
from tensyl.shells.lands import Land, validate_regions
from tensyl.shells.loads import Edge, Joint
from tensyl.shells.topology import Cavity, Layout, Ring, compile_layout
from tensyl.walls import PreparedSection

if TYPE_CHECKING:
    from tensyl.shells.equilibrium import PreparedAssembly
    from tensyl.shells.stage import PreparedStage
    from tensyl.shells.topology import Attachment

# Smooth, bounded meridians only. The integrands do not depend on the mesh.
_POINTS, _WEIGHTS = np.polynomial.legendre.leggauss(48)


@dataclass(frozen=True, slots=True, kw_only=True)
class Shell:
    """A bounded reference surface with a panel and named replacement regions.

    The radius locates the section datum, normally the skin midplane.
    Axis 1 runs toward increasing axial station and axis 2 toward
    decreasing azimuth. Elements count meridional intervals only.
    Cluster nodes at one or both ends without changing the definition
    of u. Read stations for the exact element boundaries in part coordinates.
    """

    surface: Profile
    section: PreparedSection
    elements: int = 32
    regions: tuple[Land, ...] = ()
    cluster: Literal["start", "end", "both"] | None = None
    stations: np.ndarray = field(init=False, repr=False, compare=False)
    length: float = field(init=False, repr=False)
    arc_length: float = field(init=False, repr=False)
    area: float = field(init=False, repr=False)
    volume: float = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if not isinstance(self.section, PreparedSection):
            raise TypeError("Use section=ts.prepare(wall) to attach a section to a shell.")
        if (
            isinstance(self.elements, bool)
            or not isinstance(self.elements, int)
            or self.elements < 1
        ):
            raise ValueError("elements must be a positive integer.")
        if self.cluster not in (None, "start", "end", "both"):
            raise ValueError("Use cluster='start', 'end', 'both' or None for uniform intervals.")
        object.__setattr__(self, "regions", tuple(self.regions))
        validate_regions(self)
        u = np.arange(self.elements + 1) / self.elements
        # Keep refinement nested and the shortest parameter interval at
        # least 1/32 of uniform. Without this floor the bending terms grow
        # as N^6 at a clustered end. See the joint sensitivity benchmark.
        if self.cluster == "start":
            u = np.maximum(u**2, u / 32)
        elif self.cluster == "end":
            u = 1 - np.maximum((1 - u) ** 2, (1 - u) / 32)
        elif self.cluster == "both":
            half = np.minimum(u, 1 - u)
            mapped = np.maximum(np.sin(np.pi / 2 * half) ** 2, half / 32)
            u = np.where(u < 0.5, mapped, 1 - mapped)
        u[0], u[-1] = 0.0, 1.0
        if not np.all(np.diff(u) > 0.0):
            raise ValueError("Element stations are indistinguishable. Reduce the element count.")
        u.setflags(write=False)
        object.__setattr__(self, "stations", u)
        profile = meridian(self.surface, (_POINTS + 1) / 2)
        speed = profile.speed
        r = profile.radius
        object.__setattr__(self, "length", float(meridian(self.surface, 1.0).x))
        object.__setattr__(self, "arc_length", float(_WEIGHTS @ speed / 2))
        object.__setattr__(self, "area", float(np.pi * (_WEIGHTS @ (r * speed))))
        object.__setattr__(self, "volume", float(0.5 * np.pi * (_WEIGHTS @ (r * r * profile.x_u))))

    def _parameter(self, element, local):
        if self.cluster is None:
            return (element[..., None] + local) / self.elements
        a = self.stations[element, None]
        b = self.stations[element + 1, None]
        return np.where(local == 1.0, b, a + (b - a) * local)

    @property
    def mass(self) -> float | None:
        """Use the section areal mass at the reference surface."""
        density = self.section.areal_mass
        if density is None:
            return None
        mass = density * self.area
        for band in self.regions:
            if band.section.areal_mass is None:
                return None
            mass += band.area(self) * (band.section.areal_mass - density)
        return mass


def _parallel_volume(parts: Mapping[str, Shell], z: float) -> float:
    """Integrate π (r+z t_x)² (1-z k_s) dx on the offset meridian.

    The normal derivative along the meridian is -k_s times the tangent.
    Both parallel stretches must stay positive. On lines, spheres and
    bounded ellipsoidal heads their extrema are at an end. A circular
    transition can also have an interior horizontal tangent.
    """
    volume = 0.0
    names = tuple(parts)
    for name, part in parts.items():
        s = part.surface
        points = [0.0, 1.0]
        if isinstance(s, CircularArc) and s.angle_start * s.angle_end < 0:
            points.append(-s.angle_start / (s.angle_end - s.angle_start))
        stations = meridian(s, points)
        for i, edge in enumerate((names[0], names[-1])):
            if name == edge and stations.radius[i] > 0 and abs(stations.tangent[i, 1]) > 1e-11:
                raise ValueError("An offset pressure face requires an axial tangent at each cut.")
        if np.any(1 - z * stations.curvature <= 1e-13):
            raise ValueError(f"The pressure offset reaches a curvature center on {name!r}.")
        p = meridian(s, (_POINTS + 1) / 2)
        radius = p.radius + z * p.tangent[..., 0]
        dx = p.x_u * (1 - z * p.curvature[..., 0])
        volume += float(0.5 * np.pi * (_WEIGHTS @ (radius * radius * dx)))
    if not np.isfinite(volume) or volume <= 0:
        raise ValueError("An offset pressure face needs a finite positive volume.")
    return volume


@dataclass(frozen=True, slots=True)
class Assembly:
    """Weld named shells together in mapping order, from smaller to larger x.

    An interface shares the radius, displacement and tangent plane.
    Section properties and reference curvature may change. Sharp corners,
    datum steps, branches and flexible joints need separate connection models.

    pressure_offset is the signed outward distance to a single smooth,
    parallel pressure face in both the reference and loaded configurations.
    volume is enclosed by the datum. pressure_volume is enclosed by this
    face, with planar closures at cuts. The two agree by default.
    """

    parts: Mapping[str, Shell]
    pressure_offset: float = field(default=0.0, kw_only=True)
    rings: Mapping[str, Ring] | None = field(default=None, kw_only=True)
    cavities: Mapping[str, Cavity] = field(default_factory=dict, kw_only=True)
    layout: Layout | None = field(default=None, init=False, repr=False)
    pressure_volume: float = field(init=False)
    _origins: Mapping[str, float] = field(init=False, repr=False)
    length: float = field(init=False)
    area: float = field(init=False)
    volume: float = field(init=False)
    mass: float | None = field(init=False)
    closed: bool = field(init=False)

    def __post_init__(self) -> None:
        if not self.parts:
            raise ValueError("An assembly needs at least one named shell.")
        parts = dict(self.parts)
        if self.rings is not None or self.cavities:
            if not all(isinstance(s, Shell) for s in parts.values()):
                raise TypeError("Each part must be a Shell.")
            if self.pressure_offset:
                raise ValueError("Graph surfaces use each shell datum. Model offsets with rings.")
            layout = compile_layout(parts, self.rings or {}, self.cavities)
            for key, value in (
                ("parts", parts),
                ("rings", self.rings or {}),
                ("cavities", self.cavities),
            ):
                object.__setattr__(self, key, MappingProxyType(dict(value)))
            object.__setattr__(self, "layout", layout)
            object.__setattr__(self, "_origins", layout.origins)
            object.__setattr__(self, "length", max(x for x, _ in layout.points.values()))
            object.__setattr__(self, "area", sum(s.area for s in parts.values()))
            object.__setattr__(self, "volume", sum(layout.volumes.values()))
            object.__setattr__(self, "pressure_volume", self.volume)
            masses = [s.mass for s in parts.values()]
            object.__setattr__(
                self, "mass", None if None in masses else sum(m for m in masses if m is not None)
            )
            object.__setattr__(self, "closed", not layout.cuts)
            return
        x = 0.0
        origins = {}
        last = None
        previous = ""
        start_is_pole = False
        for name, part in parts.items():
            if not isinstance(name, str) or not name.strip():
                raise ValueError("Each shell needs a nonempty name.")
            if not isinstance(part, Shell):
                raise TypeError(f"{name!r} must be a Shell.")
            boundary = meridian(part.surface, [0.0, 1.0])
            if last is None:
                start_is_pole = bool(boundary.radius[0] == 0)
            else:
                joint = f"Joint {previous!r} to {name!r}"
                a, b = last.radius[1], boundary.radius[0]
                if a == 0.0 or b == 0.0:
                    raise ValueError(f"{joint} cannot join two parts at a pole.")
                if not np.isclose(a, b, rtol=1.0e-11, atol=0.0):
                    raise ValueError(f"{joint} has unequal reference radii {a:g} and {b:g}.")
                if not np.allclose(last.tangent[1], boundary.tangent[0], rtol=0.0, atol=1.0e-11):
                    raise ValueError(f"{joint} has a corner. Supply a tangent transition.")
            origins[name] = x
            x += part.length
            previous = name
            last = boundary
        assert last is not None
        object.__setattr__(self, "parts", MappingProxyType(parts))
        object.__setattr__(self, "_origins", MappingProxyType(origins))
        object.__setattr__(self, "length", x)
        object.__setattr__(self, "area", sum(p.area for p in parts.values()))
        object.__setattr__(self, "volume", sum(p.volume for p in parts.values()))
        z = finite_number(self.pressure_offset, name="pressure_offset")
        object.__setattr__(self, "pressure_offset", z)
        object.__setattr__(
            self, "pressure_volume", _parallel_volume(parts, z) if z else self.volume
        )
        masses = [part.mass for part in parts.values()]
        mass = None if None in masses else sum(m for m in masses if m is not None)
        object.__setattr__(self, "mass", mass)
        object.__setattr__(self, "closed", start_is_pole and bool(last.radius[1] == 0))

    @property
    def patterned(self):
        return any(p.regions for p in self.parts.values())

    @property
    def region_map(self):
        return MappingProxyType(
            {(name, band.name): band for name, part in self.parts.items() for band in part.regions}
        )

    def at(self, part: str, *, u: ArrayLike) -> Meridian:
        """Evaluate a named part on the assembly axis, including either side of a joint."""
        if part not in self.parts:
            raise KeyError(f"Unknown part {part!r}. Choose one of {tuple(self.parts)}.")
        local = meridian(self.parts[part].surface, u)
        return replace(local, x=local.x + self._origins[part])

    def isolate(self, *names: str, elements: slice | None = None) -> Assembly:
        """Retain named shells and expose the cut rings. A slice selects whole elements."""
        from tensyl.geometry.meridian import ProfileSlice

        if not names or len(set(names)) != len(names) or not set(names) <= self.parts.keys():
            raise ValueError("Select existing, distinct shell names.")
        selected = {p: self.parts[p] for p in names}
        ends = {f"{p}.{side}" for p in names for side in ("start", "end")}
        if elements is not None:
            if len(names) != 1 or not isinstance(elements, slice):
                raise ValueError("Supply one shell and a contiguous element slice.")
            p = names[0]
            part = selected[p]
            i, j, step = elements.indices(part.elements)
            if i >= j or step != 1:
                raise ValueError("Select a nonempty contiguous element span.")
            if i:
                ends.remove(p + ".start")
            if j < part.elements:
                ends.remove(p + ".end")
            selected[p] = replace(
                part,
                surface=ProfileSlice(part.surface, part.stations[i], part.stations[j]),
                regions=tuple(
                    cut
                    for band in part.regions
                    if (cut := band.clipped(part.stations[i], part.stations[j])) is not None
                ),
                elements=j - i,
                cluster=None,
            )
        keys = list(self.parts)
        if self.pressure_offset:
            # Only a contiguous chain with axial cuts admits this parallel
            # pressure datum. The Assembly constructor checks the cut tangents.
            first = keys.index(names[0])
            if tuple(keys[first : first + len(names)]) != names:
                raise ValueError("Keep a contiguous chain in order on an offset pressure face.")
            return Assembly(selected, pressure_offset=self.pressure_offset)
        original = (
            self.layout.rings
            if self.layout
            else {
                f"{a}__{b}": Ring(a + ".end", b + ".start")
                for a, b in zip(keys, keys[1:], strict=False)
            }
        )
        rings = {}
        for key, r in original.items():
            kept = [e for e in r.ends if e in ends]
            if kept and key not in kept:
                rings[key] = Ring(
                    *kept,
                    radius=r.radius,
                    attachments={e: v for e, v in r.attachments.items() if e in kept},
                )
        cavities = {
            k: c
            for k, c in self.cavities.items()
            if elements is None and set(c.parts) <= set(names)
        }
        return Assembly(selected, rings=rings, cavities=cavities)

    @property
    def joints(self) -> tuple[Joint, ...]:
        """Interior circles in the same order as the parts."""
        names = tuple(self.parts)
        if self.layout:
            raise ValueError("Use assembly.layout.rings for a branched assembly.")
        return tuple(Joint(a, b) for a, b in zip(names[:-1], names[1:], strict=True))

    @overload
    def prepare(
        self, *, supports: Mapping[str, Edge | Attachment], quadrature: int = 5
    ) -> PreparedStage: ...

    @overload
    def prepare(
        self,
        *,
        start: Edge | None = None,
        end: Edge | None = None,
        supports: Mapping[Joint, Edge] | None = None,
        quadrature: int = 5,
    ) -> PreparedAssembly: ...

    def prepare(
        self,
        *,
        start: Edge | None = None,
        end: Edge | None = None,
        supports: Mapping | None = None,
        quadrature: int = 5,
    ) -> Any:
        """Prepare a reusable nonlinear solver with explicit cut restraints.

        Omit a restraint at a pole. Use Edge() for a free cut end.
        Use supports={Joint(left,right): Edge(...)} to restrain an interior ring.
        The optional solver dependencies load only when called.
        """
        try:
            from tensyl.shells.equilibrium import PreparedAssembly
        except ModuleNotFoundError as exc:
            if exc.name not in ("scipy", "jax", "jaxlib"):
                raise
            raise ImportError(
                "Shell analysis requires the solver extra. "
                "Run uv sync --extra solver in the checkout."
            ) from exc
        if self.layout is not None:
            from tensyl.shells.stage import PreparedStage

            if start or end:
                raise ValueError("Use supports keyed by ring or cut name.")
            return PreparedStage(self, supports or {}, quadrature)
        return PreparedAssembly(
            self, start=start, end=end, supports=supports, quadrature=quadrature
        )
