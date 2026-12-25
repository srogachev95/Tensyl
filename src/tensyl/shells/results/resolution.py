"""Resolution of a smeared shell relative to the response it actually produced."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal

import numpy as np

from tensyl.core.validity import ValidityThresholds
from tensyl.walls.drawing import Orthogrid

DEFAULT_THRESHOLDS = ValidityThresholds()

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from tensyl.shells.element._mesh import Mesh
    from tensyl.shells.results.sampling import FieldQueries
    from tensyl.shells.results.solution import ShellState
    from tensyl.shells.system._angular import Angular
    from tensyl.walls.section import PreparedSection


@dataclass(frozen=True, slots=True)
class Resolution:
    """Length-scale evidence for one part. Direction pairs are meridian and hoop.

    For a mode, participation is the share of integrated squared displacement.
    For strength it is the share of integrated mechanical strain energy.
    variation is inverse half-wavelength or normalized strain gradient. A zero
    means no observed variation. Missing geometry leaves a ratio unknown.
    """

    part: str
    response: Literal["mode", "strain"]
    participation: float
    peak_u: float | None
    pitch: tuple[float, float] | None
    height: float | None
    pitch_source: str
    h_over_R: float | None
    p_over_R: tuple[float, float] | None
    variation: tuple[float, float] | None
    p_over_response: tuple[float, float] | None
    elements_per_half_wave: float | None
    findings: tuple[str, ...]
    strain_jump: float | None = None
    region: str | None = None

    @property
    def half_wave(self) -> tuple[float, float] | None:
        """Effective meridional and hoop mode half-wavelengths. Constant gives infinity."""
        if self.variation is None or self.response != "mode":
            return None
        s, h = self.variation
        return (1 / s if s else float("inf"), 1 / h if h else float("inf"))

    @property
    def needs_review(self) -> bool:
        """Review the findings before using this averaged result in sizing."""
        return bool(self.findings)


def _geometry(section: PreparedSection):
    context = section.context
    cell = section.cell
    pitch = None
    source = "unknown"
    if context is not None and context.pitch is not None:
        pitch = (context.pitch, context.pitch)
        source = "specified"
    elif isinstance(section.wall, Orthogrid):
        pitch = (section.wall.rings.pitch, section.wall.stringers.pitch)
        source = "drawing"
    elif cell is not None and cell.geometry is not None:
        # Span of the full primitive parallelogram projected onto each wall axis.
        a, b = cell.geometry.repeat_vectors
        pitch = (abs(a.e1) + abs(b.e1), abs(a.e2) + abs(b.e2))
        source = "projected_cell"
    elif cell is not None and cell.family_pitches:
        p = max(cell.family_pitches)
        pitch = (p, p)
        source = "largest_spacing"
    elif cell is None and section.layers:
        source = "continuous"
    height = None if context is None else context.characteristic_height
    if height is None and section.layers:
        lower, upper = section.layers[0].inward, section.layers[-1].outward
        complete = True
        if cell is not None:
            for m in cell.members:
                profile = m.section.profile
                if profile is None:
                    complete = False
                    break
                lower = min(lower, m.axial_eccentricity + profile.z_min)
                upper = max(upper, m.axial_eccentricity + profile.z_max)
        if complete:
            height = upper - lower
    return pitch, source, height


def _transition(mesh: Mesh, part: str, u: float, width: float):
    """A peak within one bay of a cut or ABD change has no uniform neighborhood."""
    from scipy.special import roots_legendre

    span = mesh.spans[part]
    for end, index in ((0, span.start), (1, span.stop)):
        # Arc length to a part end, including a possible nonuniform parameter.
        g, w = roots_legendre(8)
        ds = abs(end - u) / 2
        distance = ds * float(w @ mesh.assembly.at(part, u=(end + u) / 2 + g * ds).speed)
        if distance > width:
            continue
        graph = mesh.assembly.layout
        if graph is not None:
            name = graph.ends.get(part + (".end" if end else ".start"))
            if name is not None:
                yield "peak_near_cut" if name in graph.cuts else "peak_near_joint"
            continue
        if index == 0 or index == len(mesh.abd):
            if mesh.nodes[index, 1] != 0:
                yield "peak_near_cut"
        elif not np.allclose(mesh.abd[index - 1], mesh.abd[index], rtol=1e-12, atol=0.0):
            yield "peak_near_stiffness_change"


def _report(
    mesh: Mesh,
    part: str,
    response: Literal["mode", "strain"],
    participation: float,
    peak: float | None,
    variation: tuple[float, float] | None,
    thresholds: ValidityThresholds,
    elements: float | None = None,
    strain_jump: float | None = None,
    section: PreparedSection | None = None,
    region: str | None = None,
) -> Resolution:
    if section is None:
        section = mesh.assembly.parts[part].section
    pitch, source, height = _geometry(section)
    bounds = mesh.assembly.parts[part].stations
    u = np.r_[bounds, 0.5 * (bounds[:-1] + bounds[1:])]
    ks, kh = np.max(abs(mesh.assembly.at(part, u=u).curvature), axis=0)
    h_ratio = None if height is None else float(max(ks, kh) * height)
    p_ratio = None if pitch is None else (float(ks * pitch[0]), float(kh * pitch[1]))
    response_ratio = None
    findings: list[str] = []
    if region is not None:
        findings.append("review_land_boundary")
    if height is None:
        findings.append("height_unknown")
    elif h_ratio is not None and h_ratio >= thresholds.h_over_R:
        findings.append("height_over_radius")
    if source == "unknown":
        findings.append("pitch_unknown")
    if variation is None:
        findings.append("response_unresolved")
    if pitch is not None and p_ratio is not None:
        if peak is not None:
            findings.extend(_transition(mesh, part, peak, pitch[0]))
        if variation is not None:
            response_ratio = (float(pitch[0] * variation[0]), float(pitch[1] * variation[1]))
        for j, axis in enumerate(("meridian", "hoop")):
            if p_ratio[j] >= thresholds.p_over_R:
                findings.append(f"{axis}_pitch_over_radius")
            if response_ratio is not None and response_ratio[j] >= thresholds.p_over_L_response:
                findings.append(
                    f"{axis}_pitch_over_{'half_wave' if response == 'mode' else 'strain_length'}"
                )
    return Resolution(
        part,
        response,
        float(participation),
        peak,
        pitch,
        height,
        source,
        h_ratio,
        p_ratio,
        variation,
        response_ratio,
        elements,
        tuple(dict.fromkeys(findings)),
        strain_jump,
        region,
    )


def mode_resolution(
    mesh: Mesh,
    orders: Sequence[int],
    amplitude: np.ndarray,
    thresholds: ValidityThresholds,
    *,
    local: np.ndarray | None = None,
    space: Angular | None = None,
):
    """Area-weighted RMS spatial frequencies of physical displacement amplitudes.

    amplitude contains complex coefficients in Re(q exp(i n theta)) convention,
    including all three meridional slopes. Parseval weighting is 1 at zero
    and 1/2 for a nonconstant real wave. No circumference mesh is formed.
    """
    from scipy.special import roots_legendre

    n = np.array(orders, dtype=float)
    raw = amplitude[mesh.indices] if local is None else local
    q = raw * np.r_[1.0 if n[0] == 0 else np.sqrt(0.5), np.full(raw.shape[-1] - 1, np.sqrt(0.5))]
    values = np.einsum("eqijk,ekn->eqijn", mesh.shape[:, :, :2], q, optimize=True)
    power = np.sum(abs(values[:, :, 0]) ** 2, axis=2)
    weight = mesh.weights
    displacement = np.sum(power, axis=-1)
    meridional = np.sum(abs(values[:, :, 1]) ** 2, axis=(-2, -1))
    angular = power[..., : len(n)] @ n**2
    if space and space.knots:
        a = values[:, :, 0, :, len(n) :]
        co = np.stack((a.real, -a.imag), axis=-1).reshape(*a.shape[:-1], -1)
        d = space.phi[:, 1, space.core :]
        gram = d.T @ (space.weights[:, None] * d)
        angular += 2 * np.sum((co @ gram) * co, axis=(-2, -1))
    angular = angular / mesh.reference[..., 0] ** 2
    total = float(np.sum(weight * displacement))
    if not total > 0:
        raise ValueError("Mode has no displacement at the quadrature points.")
    stations = (1 + roots_legendre(mesh.quadrature)[0]) / 2
    reports = []
    for part, span in mesh.spans.items():
        sq = displacement[span]
        area = weight[span]
        norm = float(np.sum(area * sq))
        peak = variation = elements = None
        if norm > np.finfo(float).eps ** 2 * total:
            shell = mesh.assembly.parts[part]
            u = shell._parameter(np.arange(len(sq)), stations)
            i, j = np.unravel_index(np.argmax(sq), sq.shape)
            if np.ptp(sq) > 1e-10 * np.max(sq):
                peak = float(u[i, j])
            s = float(np.sqrt(np.sum(area * meridional[span]) / norm) / np.pi)
            h = float(np.sqrt(np.sum(area * angular[span]) / norm) / np.pi)
            variation = (s, h)
            size = mesh.assembly.at(part, u=u).speed * np.diff(shell.stations)[:, None]
            rate = float(np.sqrt(np.sum(area * meridional[span] * size**2) / norm) / np.pi)
            if rate:
                elements = 1.0 / rate
        reports.append(
            _report(mesh, part, "mode", norm / total, peak, variation, thresholds, elements)
        )
    return tuple(reports)


def _strip_rates(
    elastic: np.ndarray, theta: np.ndarray, radius: np.ndarray, s_step: np.ndarray, copies: int
):
    """Within-strip gradients, with a moving-boundary correction on a head."""
    shape = (*radius.shape, copies, -1)
    angles = theta.reshape(shape)
    y = elastic.reshape(*shape, elastic.shape[-1])
    step = np.diff(angles, axis=3)
    if np.any(step <= 0.0):
        raise ValueError("A land or its adjacent panel is too narrow to sample.")
    dtheta = np.diff(y, axis=3) / step[..., None]
    hoop = np.linalg.norm(dtheta, axis=-1) / radius[..., None, None]
    # Compare at fixed azimuth. As r changes, the physical edges of a
    # fixed-width region move in theta. Subtract dY/dtheta * dtheta
    # from the increment following each sample line.
    delta = np.diff(y, axis=1)
    drift = np.diff(angles, axis=1)
    if np.any(drift):
        gradient = np.gradient(y, axis=3, edge_order=2) / step[..., :1, None]
        delta -= (gradient[:, 1:] + gradient[:, :-1]) * 0.5 * drift[..., None]
    ds = np.linalg.norm(delta, axis=-1) / s_step[..., None, None]
    return np.max(ds), np.max(hoop)


def _strain_rates(mesh: Mesh, state: ShellState, period: float, copies: int):
    """Peak one-sided rates in the section's elastic energy norm.

    Whiten mechanical resultants with ABD = L L.T, so ||L^-1 r||²
    equals twice the strain energy of the effective elastic section.
    No ratio of a force to a moment is needed.
    """
    sec = state.section
    forces = np.concatenate((state.membrane_force, state.moment), axis=-1)
    factor = np.linalg.cholesky(sec.abd)
    elastic = np.linalg.solve(factor, forces.reshape(-1, 6).T).T.reshape(forces.shape)
    magnitude = np.linalg.norm(elastic, axis=-1)
    peak = float(np.max(magnitude))
    u = state.u[:, :, 0]
    profile = mesh.assembly.at(state.part, u=u)
    s_step = np.diff(u, axis=1) * mesh.assembly.at(state.part, u=0.5 * (u[:, :-1] + u[:, 1:])).speed
    if copies:
        shape = (*u.shape, copies, -1)
        energy = np.trapezoid(magnitude.reshape(shape) ** 2, state.theta.reshape(shape), axis=3)
        linear_density = profile.radius * energy.sum(axis=2) / period
    else:
        linear_density = profile.radius * np.mean(magnitude**2, axis=2)
    work = 0.5 * float(np.sum(s_step * (linear_density[:, :-1] + linear_density[:, 1:])))
    if peak == 0:
        return work, None, None, None
    i, j, _ = np.unravel_index(np.argmax(magnitude), magnitude.shape)
    peak_u = float(u[i, j]) if np.ptp(magnitude) > 1e-10 * peak else None
    if copies:
        s, h = _strip_rates(elastic, state.theta, profile.radius, s_step, copies)
        meridian, hoop = float(s / peak), float(h / peak)
    else:
        ds = np.linalg.norm(np.diff(elastic, axis=1), axis=-1) / s_step[:, :, None]
        meridian = float(np.max(ds) / peak)
        hoop = 0.0
    if not copies and elastic.shape[2] > 1:
        delta = np.roll(elastic, -1, axis=2) - elastic
        step = profile.radius[:, :, None] * (period / elastic.shape[2])
        rate = np.divide(
            np.linalg.norm(delta, axis=-1), step, out=np.zeros_like(magnitude), where=step > 0
        )
        hoop = float(np.max(rate) / peak)
    jump = np.linalg.norm(elastic[:-1, -1] - elastic[1:, 0], axis=-1)
    if copies:
        adjacent = np.isclose(u[:-1, -1], u[1:, 0], rtol=0, atol=1e-14)
        adjacent &= np.all(
            np.isclose(state.theta[:-1, -1], state.theta[1:, 0], rtol=0, atol=1e-14), axis=-1
        )
        jump = jump[adjacent]
    return work, peak_u, (meridian, hoop), float(np.max(jump, initial=0.0) / peak)


def strain_resolution(
    solution: FieldQueries,
    samples: int,
    angles: int | None,
    thresholds: ValidityThresholds,
    *,
    on_sample: Callable[[ShellState], None] | None = None,
):
    """Consume one part at a time, optionally sharing samples with strength reporting."""
    mesh = solution.model.base._mesh
    rates: dict[
        tuple[str, str | None],
        tuple[float, float | None, tuple[float, float] | None, float | None, PreparedSection],
    ] = {}
    period = 2 * np.pi / getattr(solution.model, "repeats", 1)
    for name in mesh.assembly.parts:
        from tensyl.shells.drawing.lands import tiled

        shell = mesh.assembly.parts[name]
        copies = 0
        if shell.regions:
            copies = 1 if tiled(shell) else shell.regions[0].count // solution.model.repeats
        for region in ("acreage", *(b.name for b in shell.regions)) if shell.regions else (None,):
            state = solution.sample(name, region=region, samples_per_element=samples, angles=angles)
            rates[name, region] = (*_strain_rates(mesh, state, period, copies), state.section)
            if on_sample is not None:
                on_sample(state)
    total = sum(row[0] for row in rates.values())
    return tuple(
        _report(
            mesh,
            name,
            "strain",
            work / total if total else 0.0,
            peak,
            rate,
            thresholds,
            strain_jump=jump,
            section=section,
            region=region,
        )
        for (name, region), (work, peak, rate, jump, section) in rates.items()
    )
