"""Prepare a wall once, then evaluate many load or strain states."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Literal

import numpy as np
from numpy.typing import ArrayLike

from tensyl.cells import CanonicalUnitCell
from tensyl.core.constitutive import ABDStiffness
from tensyl.core.conventions import DEFAULT_FRAME, DEFAULT_STRAIN_CONVENTION, Frame2D
from tensyl.core.thermal import ThermalResultants
from tensyl.core.typing import FloatArray
from tensyl.core.validity import ValidityContext, ValidityReport, ValidityThresholds
from tensyl.core.validity_checks import _validity_report, validity_report_for_stiffness
from tensyl.homogenizers import EnergyHomogenizer
from tensyl.homogenizers.tangent_plane import _beam_stiffness, _member_transform
from tensyl.materials import isotropic_plate
from tensyl.walls.drawing import Orthogrid, Skin
from tensyl.walls.state import MemberResponse, SectionState, _components, _readonly, _real

if TYPE_CHECKING:
    from tensyl.periodic._orthogrid import OrthogridCell
    from tensyl.periodic.stability import LocalStability

type Wall = Skin | Orthogrid | CanonicalUnitCell | ABDStiffness


def _solve(matrix: FloatArray, rhs: FloatArray) -> FloatArray:
    # All leading axes share one section. Factor it once for every right hand side.
    try:
        return np.linalg.solve(matrix, rhs.reshape(-1, matrix.shape[0]).T).T.reshape(rhs.shape)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Singular section. Check stiffness and imposed constraints.") from exc


@dataclass(frozen=True, slots=True, eq=False, repr=False)
class PreparedSection:
    """A linear elastic section with its drawing, datum and recovery operators.

    Use prepare() to build one. The six-component tangent uses engineering
    shear and twist. Its upper right 3 by 3 block maps curvature to membrane
    force. The final two transverse shear components of the analytical
    model are available separately through As.
    """

    wall: Wall
    model: str
    abd: FloatArray
    As: FloatArray | None
    areal_mass: float | None
    frame: Frame2D
    reference: str
    validity: ValidityReport
    assumptions: tuple[str, ...]
    thermal: ThermalResultants | None
    cell: CanonicalUnitCell | None = None
    _members: FloatArray | None = field(default=None, repr=False)

    _periodic: OrthogridCell | None = field(default=None, repr=False)

    @property
    def cell_residual(self) -> float | None:
        """Relative unbalanced free forces in the six periodic cell tests."""
        return None if self._periodic is None else self._periodic.residual

    @property
    def pressure_resultants(self) -> FloatArray | None:
        """Six equivalent section loads per unit outward bay pressure."""
        return None if self._periodic is None else self._periodic.pressure_resultants

    def __repr__(self) -> str:
        return (
            f"PreparedSection({type(self.wall).__name__}, model={self.model!r}, "
            f"reference={self.reference!r}, areal_mass={self.areal_mass!r}, "
            f"warnings={self.validity.warnings!r})"
        )

    @property
    def A(self) -> FloatArray:
        """Extensional stiffness at fixed curvature."""
        return self.abd[:3, :3]

    @property
    def B(self) -> FloatArray:
        """Membrane–bending coupling at the selected reference."""
        return self.abd[:3, 3:]

    @property
    def D(self) -> FloatArray:
        """Bending stiffness at fixed reference strain."""
        return self.abd[3:, 3:]

    @property
    def capabilities(self) -> tuple[str, ...]:
        """The responses supported by this particular preparation."""
        names = ["membrane", "bending"]
        if self.As is not None:
            names.append("shear_stiffness")
        if self.thermal is not None:
            names.append("uniform_temperature")
        if self._members is not None:
            names.append("member_loads")
        if isinstance(self.wall, (Skin, Orthogrid)):
            names.append("skin_stress")
        if self._periodic is not None:
            names.extend(("plate_stress", "local_buckling"))
        if self.pressure_resultants is not None:
            names.append("bay_pressure")
        return tuple(names)

    def prepare_local(
        self,
        *,
        support: Literal["grid_lines", "free"],
        phases: ArrayLike | None = None,
        preload: SectionState | None = None,
        cache_phases: int = 12,
    ) -> LocalStability:
        """Prepare a local buckling search with fixed supports and optional preload.

        Use radians in (axis 1, axis 2) order. The default ten samples
        correspond to phase_grid(4). Refine phases and plate spans separately.
        """
        if self._periodic is None:
            raise ValueError("Local stability requires a periodic section.")
        from tensyl.periodic.stability import LocalStability

        return LocalStability(
            self, support=support, phases=phases, preload=preload, cache_phases=cache_phases
        )

    def _states(
        self,
        first: FloatArray,
        second: FloatArray,
        delta_temperature: ArrayLike,
        bay_pressure: ArrayLike,
    ) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]:
        delta = _real(delta_temperature, "delta_temperature")
        pressure = _real(bay_pressure, "bay_pressure")
        if self.pressure_resultants is None and np.any(pressure != 0):
            raise ValueError("Set stringer_pressure_share on a periodic section for bay_pressure.")
        if self.thermal is None and np.any(delta != 0):
            raise ValueError("Temperature changes require known thermal expansion for this wall.")
        try:
            shape = np.broadcast_shapes(
                first.shape[:-1], second.shape[:-1], delta.shape, pressure.shape
            )
        except ValueError as exc:
            raise ValueError(
                f"State axes {first.shape[:-1]}, {second.shape[:-1]} and temperature "
                f"{delta.shape} and bay pressure {pressure.shape} cannot broadcast."
            ) from exc
        thermal = np.zeros(6) if self.thermal is None else self.thermal.equivalent_load(1.0)[:6]
        offset = delta[..., None] * thermal
        if self.pressure_resultants is not None:
            offset = offset + pressure[..., None] * self.pressure_resultants
        return (
            np.broadcast_to(first, shape + (3,)),
            np.broadcast_to(second, shape + (3,)),
            np.broadcast_to(delta, shape),
            np.broadcast_to(pressure, shape),
            offset,
        )

    def evaluate(
        self,
        *,
        strain: ArrayLike,
        curvature: ArrayLike,
        delta_temperature: ArrayLike = 0.0,
        bay_pressure: ArrayLike = 0.0,
    ) -> SectionState:
        """Apply total midplane strain and curvature to get mechanical resultants.

        Each component array has shape (..., 3) in 11, 22, engineering 12
        order. Leading axes broadcast with temperature change and outward
        bay pressure. Pressure requires the periodic transfer model.
        """
        eps, k, dt, pressure, offset = self._states(
            _components(strain, "strain"),
            _components(curvature, "curvature"),
            delta_temperature,
            bay_pressure,
        )
        return self._response(np.concatenate((eps, k), axis=-1), dt, pressure, offset)

    def solve(
        self,
        *,
        membrane_force: ArrayLike,
        moment: ArrayLike | None = None,
        curvature: ArrayLike | None = None,
        delta_temperature: ArrayLike = 0.0,
        bay_pressure: ArrayLike = 0.0,
    ) -> SectionState:
        """Solve for strain given line forces and either moment or curvature.

        Set moment to three zeros for free bending. Set curvature to three
        zeros to hold the wall flat and obtain the reaction moment. Each
        triple ends in (11, 22, 12), with tension positive. Leading axes
        broadcast with one another, delta_temperature and bay_pressure.
        """
        if moment is not None and curvature is None:
            constraint = _components(moment, "moment")
        elif curvature is not None and moment is None:
            constraint = _components(curvature, "curvature")
        else:
            raise ValueError("Supply exactly one of moment (free to bend) or curvature (held).")
        force, other, dt, pressure, offset = self._states(
            _components(membrane_force, "membrane_force"),
            constraint,
            delta_temperature,
            bay_pressure,
        )
        if moment is not None:
            eta = _solve(self.abd, np.concatenate((force, other), axis=-1) + offset)
        else:
            eps = _solve(self.A, force + offset[..., :3] - other @ self.B.T)
            eta = np.concatenate((eps, other), axis=-1)
        return self._response(eta, dt, pressure, offset)

    def _response(
        self, eta: FloatArray, dt: FloatArray, pressure: FloatArray, offset: FloatArray
    ) -> SectionState:
        eta = _readonly(eta)
        resultant = _readonly(eta @ self.abd.T - offset)
        return SectionState(
            self,
            eta[..., :3],
            eta[..., 3:],
            resultant[..., :3],
            resultant[..., 3:],
            _readonly(dt.copy()),
            _readonly(pressure.copy()),
        )

    def _recover(self, state: SectionState) -> MemberResponse:
        if self._periodic is not None and self._members is not None:
            loads = state._mechanical() @ self._members.T
            values = _readonly(loads.reshape(*state.strain.shape[:-1], 2, 3))
            return MemberResponse(
                ("stringer", "ring"), values[..., 0], values[..., 1], values[..., 2]
            )
        if self.cell is None or self._members is None:
            raise ValueError("Member recovery requires a cell with rib sections and offsets.")
        combined = np.concatenate(
            (state.strain, state.curvature, state.delta_temperature[..., None]), axis=-1
        )
        values = combined @ self._members.T
        labels = (
            ("stringer", "ring")
            if isinstance(self.wall, Orthogrid)
            else tuple(m.label for m in self.cell.members)
        )
        loads = _readonly(values.reshape(*combined.shape[:-1], len(labels), 5))
        return MemberResponse(
            labels, loads[..., 0], loads[..., 3], loads[..., 2], loads[..., 1], loads[..., 4]
        )


def _member_map(cell: CanonicalUnitCell) -> FloatArray:
    rows = []
    for m in cell.members:
        matrix = np.empty((5, 7))
        matrix[:, :6] = _beam_stiffness(m.section) @ _member_transform(m)[:, :6]
        matrix[:, 6] = 0.0
        if m.section.thermal_expansion is not None:
            matrix[0, 6] = -m.section.EA * m.section.thermal_expansion
        rows.append(matrix)
    return _readonly(np.vstack(rows))


def _periodic_section(
    wall: Orthogrid,
    context: ValidityContext,
    spans: tuple[int, int, int] | None,
    crossing: str | None,
    stringer_pressure_share: float | None,
) -> PreparedSection:
    if spans is None:
        spans = (10, 6, 3)
    if (
        not isinstance(spans, tuple)
        or len(spans) != 3
        or any(type(n) is not int or n < 1 for n in spans)
    ):
        raise ValueError("spans must be three positive integer counts along 1, 2 and web depth.")
    if crossing is None:
        crossing = "rigid"
    if crossing not in ("rigid", "released"):
        raise ValueError("Choose a 'rigid' or 'released' web crossing.")
    try:
        from tensyl.periodic._orthogrid import OrthogridCell
    except ModuleNotFoundError as exc:
        if exc.name == "scipy":
            raise ImportError("Periodic sections require SciPy. Install tensyl[solver].") from exc
        raise
    if stringer_pressure_share is not None:
        share = _real(stringer_pressure_share, "stringer_pressure_share")
        if share.ndim or not 0.0 <= share <= 1.0:
            raise ValueError("stringer_pressure_share must be a fraction in [0, 1].")
        stringer_pressure_share = float(share)
    cell = OrthogridCell(wall, spans, crossing, stringer_pressure_share)
    if context.pitch is None:
        context = replace(context, pitch=max(wall.rings.pitch, wall.stringers.pitch))
    thermal = None
    alpha = wall.material.alpha
    if alpha is not None:
        offset = cell.abd[:, :3] @ np.array([alpha, alpha, 0.0])
        thermal = ThermalResultants(offset[:3], offset[3:])
    return PreparedSection(
        wall=wall,
        model="periodic",
        abd=cell.abd,
        As=None,
        areal_mass=wall.areal_mass,
        frame=DEFAULT_FRAME,
        reference="skin_midplane",
        validity=_validity_report(cell.abd, context=context, thresholds=ValidityThresholds()),
        assumptions=(
            f"Kirchhoff-Love skin and webs on {spans} cubic spans, {crossing} crossing.",
            "Rigid skin offsets. Plate energies add through the crossing. Mass counts it once.",
        )
        + (
            ()
            if stringer_pressure_share is None
            else (
                f"Bay pressure reacts on grid lines, stringer fraction {stringer_pressure_share}.",
            )
        ),
        thermal=thermal,
        _members=_readonly(cell.web_loads()),
        _periodic=cell,
    )


def prepare(
    wall: Wall,
    *,
    model: Literal["analytical", "periodic"] = "analytical",
    spans: tuple[int, int, int] | None = None,
    crossing: Literal["rigid", "released"] | None = None,
    stringer_pressure_share: float | None = None,
    context: ValidityContext | None = None,
    thermal: ThermalResultants | None = None,
) -> PreparedSection:
    """Prepare a physical wall, a general cell or a supplied plate stiffness.

    The analytical cell uses Nemeth's tangent-plane energy model. A uniform
    Skin or Orthogrid derives thermal resultants from material.alpha. For a
    supplied stiffness or general cell, thermal must describe the entire
    section in the same frame and at the same datum. Member recovery also
    needs each member's axial expansion coefficient.

    For an Orthogrid, model="periodic" condenses a skin and two webs.
    spans gives cubic spline intervals along axes 1, 2 and depth, default
    (10, 6, 3). A released crossing relaxes the rotation tie between webs.
    Set stringer_pressure_share in [0, 1] for local pressure work, with
    the remaining fraction transferred to the rings. Omit for global only.
    """
    if model not in ("analytical", "periodic"):
        raise ValueError("Choose model='analytical' or model='periodic'.")
    if model == "periodic" and not isinstance(wall, Orthogrid):
        raise ValueError("The periodic solver requires an Orthogrid drawing.")
    if model == "analytical" and (
        spans is not None or crossing is not None or stringer_pressure_share is not None
    ):
        raise ValueError("spans, crossing and pressure transfer require model='periodic'.")
    if not isinstance(wall, (Orthogrid, Skin, CanonicalUnitCell, ABDStiffness)):
        raise TypeError("Expected a Skin, Orthogrid, CanonicalUnitCell or ABDStiffness.")
    if isinstance(wall, (Skin, Orthogrid)):
        if thermal is not None:
            raise ValueError("Set material.alpha on a physical wall instead of thermal.")
        if context is None:
            context = ValidityContext()
        if context.characteristic_height is None:
            height = wall.total_height if isinstance(wall, Orthogrid) else wall.thickness
            context = replace(context, characteristic_height=height)
        if model == "periodic" and isinstance(wall, Orthogrid):
            return _periodic_section(wall, context, spans, crossing, stringer_pressure_share)
    cell = None
    assumptions = ()
    if isinstance(wall, (Orthogrid, CanonicalUnitCell)):
        cell = wall.unit_cell() if isinstance(wall, Orthogrid) else wall
        result = EnergyHomogenizer().compute(cell, validity_context=context)
        stiffness = result.stiffness
        validity = result.validity
        assumptions = result.assumptions
        if isinstance(wall, Orthogrid):
            assumptions += (
                "Integral wall mass counts crossings once. Beam stiffness is additive.",
            )
    else:
        stiffness = (
            isotropic_plate(wall.material, wall.thickness) if isinstance(wall, Skin) else wall
        )
        validity = (
            stiffness.validity
            if stiffness.validity is not None and context is None
            else validity_report_for_stiffness(stiffness, context=context)
        )
    if stiffness.convention != DEFAULT_STRAIN_CONVENTION:
        raise ValueError("Use Tensyl's default engineering shear convention.")
    if isinstance(wall, (Skin, Orthogrid)) and wall.material.alpha is not None:
        # A uniform free temperature increment causes no force in any constituent.
        expansion = np.array([wall.material.alpha, wall.material.alpha, 0.0])
        thermal = ThermalResultants(
            stiffness.A @ expansion, stiffness.B.T @ expansion, frame=stiffness.frame
        )
    if thermal is not None:
        if (
            not thermal.frame.is_close(stiffness.frame)
            or thermal.convention != stiffness.convention
        ):
            raise ValueError("Thermal frame and convention must match the wall.")
        if cell and any(m.section.thermal_expansion is None for m in cell.members):
            raise ValueError("Thermal recovery requires thermal_expansion for each member.")
    return PreparedSection(
        wall=wall,
        model=model,
        abd=stiffness.C8[:6, :6],
        As=stiffness.As,
        areal_mass=wall.areal_mass if isinstance(wall, Orthogrid) else stiffness.areal_mass,
        frame=stiffness.frame,
        reference="skin_midplane" if isinstance(wall, (Skin, Orthogrid)) else "as_supplied",
        validity=validity,
        assumptions=assumptions,
        thermal=thermal,
        cell=cell,
        _members=None if cell is None else _member_map(cell),
    )
