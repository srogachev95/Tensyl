"""Resolution of a smeared shell relative to the response it actually produced."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal

import numpy as np
from scipy.special import roots_legendre

from tensyl.core.validity import ValidityThresholds
from tensyl.walls.drawing import Orthogrid

DEFAULT_THRESHOLDS = ValidityThresholds()

if TYPE_CHECKING:
    from tensyl.shells._mesh import Mesh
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
    elif cell is not None and "spacings" in cell.metadata:
        p = max(cell.metadata["spacings"])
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


def _transition(mesh, part, u, width):
    """A peak within one bay of a cut or ABD change has no uniform neighborhood."""
    span = mesh.spans[part]
    for end, index in ((0, span.start), (1, span.stop)):
        # Arc length to a part end, including a possible nonuniform parameter.
        g, w = roots_legendre(8)
        ds = abs(end - u) / 2
        distance = ds * float(w @ mesh.assembly.at(part, u=(end + u) / 2 + g * ds).speed)
        if distance > width:
            continue
        if index == 0 or index == len(mesh.abd):
            if mesh.nodes[index, 1] != 0:
                yield "peak_near_cut"
        elif not np.allclose(mesh.abd[index - 1], mesh.abd[index], rtol=1e-12, atol=0.0):
            yield "peak_near_stiffness_change"


def _report(
    mesh: Mesh,
    part,
    response,
    participation,
    peak,
    variation,
    thresholds,
    elements=None,
    extra: tuple[str, ...] = (),
):
    section = mesh.assembly.parts[part].section
    pitch, source, height = _geometry(section)
    u = np.linspace(0.0, 1.0, 2 * mesh.assembly.parts[part].elements + 1)
    ks, kh = np.max(abs(mesh.assembly.at(part, u=u).curvature), axis=0)
    h_ratio = None if height is None else float(max(ks, kh) * height)
    p_ratio = None if pitch is None else (float(ks * pitch[0]), float(kh * pitch[1]))
    response_ratio = None
    findings = list(extra)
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
    )


def mode_resolution(mesh: Mesh, orders, amplitude, thresholds: ValidityThresholds):
    """Area-weighted RMS spatial frequencies of physical displacement amplitudes.

    amplitude contains complex coefficients in Re(q exp(i n theta)) convention,
    including all three meridional slopes. Parseval weighting is 1 at zero
    and 1/2 for a nonconstant real wave. No circumference mesh is formed.
    """
    n = np.array(orders, dtype=float)
    q = amplitude * np.where(n == 0, 1.0, np.sqrt(0.5))
    values = np.einsum("eqijk,ekn->eqijn", mesh.shape[:, :, :2], q[mesh.indices], optimize=True)
    power = np.sum(abs(values[:, :, 0]) ** 2, axis=2)
    weight = mesh.weights
    displacement = np.sum(power, axis=-1)
    meridional = np.sum(abs(values[:, :, 1]) ** 2, axis=(-2, -1))
    angular = (power @ n**2) / mesh.reference[..., 0] ** 2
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
            i, j = np.unravel_index(np.argmax(sq), sq.shape)
            if np.ptp(sq) > 1e-10 * np.max(sq):
                peak = float((i + stations[j]) / len(sq))
            s = float(np.sqrt(np.sum(area * meridional[span]) / norm) / np.pi)
            h = float(np.sqrt(np.sum(area * angular[span]) / norm) / np.pi)
            variation = (s, h)
            size = mesh.assembly.at(
                part, u=(np.arange(len(sq))[:, None] + stations) / len(sq)
            ).speed / len(sq)
            rate = float(np.sqrt(np.sum(area * meridional[span] * size**2) / norm) / np.pi)
            if rate:
                elements = 1.0 / rate
        reports.append(
            _report(mesh, part, "mode", norm / total, peak, variation, thresholds, elements)
        )
    return tuple(reports)
