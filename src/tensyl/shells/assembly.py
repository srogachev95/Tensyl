"""Prepare shell drawings without importing the optional solver at package startup."""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING, Any, overload

from tensyl.shells.drawing.assembly import Drawing
from tensyl.shells.drawing.assembly import Shell as Shell
from tensyl.shells.drawing.loads import Edge, Joint
from tensyl.shells.drawing.topology import Attachment

if TYPE_CHECKING:
    from tensyl.shells.analysis.equilibrium import PreparedAssembly
    from tensyl.shells.analysis.stage import PreparedStage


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
            from tensyl.shells.analysis.equilibrium import PreparedAssembly
        except ModuleNotFoundError as exc:
            if exc.name not in ("scipy", "jax", "jaxlib"):
                raise
            raise ImportError(
                "Shell analysis requires the solver extra. "
                "Run uv sync --extra solver in the checkout."
            ) from exc
        if self.layout is not None:
            from tensyl.shells.analysis.stage import PreparedStage

            if start or end:
                raise ValueError("Use supports keyed by ring or cut name.")
            return PreparedStage(self, supports or {}, quadrature)
        return PreparedAssembly(
            self, start=start, end=end, supports=supports, quadrature=quadrature
        )
