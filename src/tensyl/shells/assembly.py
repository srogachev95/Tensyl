"""Prepare shell drawings without importing the optional solver at package startup."""

from __future__ import annotations

from collections.abc import Mapping
from types import MappingProxyType
from typing import TYPE_CHECKING

from tensyl.shells.drawing import inputs
from tensyl.shells.drawing.assembly import Drawing
from tensyl.shells.drawing.assembly import Shell as Shell
from tensyl.shells.drawing.loads import Edge, Joint
from tensyl.shells.drawing.topology import Attachment

if TYPE_CHECKING:
    from tensyl.shells.model import Model


class Assembly(Drawing):
    """Weld named shells together in mapping order, from smaller to larger x.

    An interface shares the radius, displacement and tangent plane.
    Section properties and reference curvature may change. Sharp corners,
    datum steps, branches and flexible joints need separate connection models.

    pressure_offset is the signed outward distance to a single smooth,
    parallel pressure face in both the reference and loaded configurations.
    volume is enclosed by the datum. pressure_volume is enclosed by this
    face, with planar closures at cuts. The two agree by default.
    """

    __slots__ = ()

    def prepare(
        self,
        *,
        start: Edge | None = None,
        end: Edge | None = None,
        supports: Mapping[Joint, Edge]
        | Mapping[str, Edge | Attachment]
        | Mapping[Joint | str, Edge | Attachment]
        | None = None,
        quadrature: int = 5,
        shared_nodes: bool = False,
    ) -> Model:
        """Prepare a reusable nonlinear solver with explicit cut restraints.

        Omit a restraint at a pole. Use Edge() for a free cut end.
        Use supports={Joint(left,right): Edge(...)} to restrain an interior ring.
        Set shared_nodes=True to compile a tangent, ordered, rigid graph
        to a chain. Use the default for individual branch actions, liquid
        fill, finite supports or extraction. Solver dependencies load on demand.
        """
        try:
            from tensyl.shells.model import Model
        except ModuleNotFoundError as exc:
            if exc.name not in ("scipy", "numba", "llvmlite"):
                raise
            raise ImportError(
                "Shell analysis requires the solver extra. "
                "Run uv sync --extra solver in the checkout."
            ) from exc

        if shared_nodes and self.layout is not None:
            aliases = inputs.shared_rings(self)
            if start is not None or end is not None:
                raise ValueError("Use supports keyed by ring or cut name.")
            if any(not isinstance(v, Edge) for v in (supports or {}).values()):
                raise ValueError("Shared nodes require Edge supports.")
            chain = Assembly(self.parts)
            joints = {}
            for key, edge in (supports or {}).items():
                if not isinstance(key, str) or key not in aliases:
                    raise ValueError("Choose supports at the named rings.")
                joints[aliases[key]] = edge
            model = Model(chain, supports=joints, quadrature=quadrature)
            if any(k in model.ring_names and model.ring_names[k] != v for k, v in aliases.items()):
                raise ValueError("A ring name conflicts with an ordered chain location.")
            model.ring_names = MappingProxyType({**model.ring_names, **aliases})
            model.cavity = next(iter(self.cavities), None)
            return model
        return Model(self, start=start, end=end, supports=supports, quadrature=quadrature)
