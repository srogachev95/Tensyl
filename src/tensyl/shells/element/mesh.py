"""Hermite interpolation that reproduces rigid rotations of the exact meridian."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from math import factorial

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.special import roots_legendre

from tensyl.core.typing import FloatArray
from tensyl.geometry.meridian import _sweep_angle, meridian
from tensyl.shells.drawing.assembly import Drawing, Shell
from tensyl.shells.element.joint import Joints

_EYE = np.eye(4)
_HERMITE = CubicHermiteSpline([0.0, 1.0], _EYE[::2], _EYE[1::2])


# (x - sin x) / x³. Direct subtraction loses the cubic basis on short
# arcs. For |x| <= pi the first omitted term is below 4e-26.
_SINE_REMAINDER = np.array([(-1) ** i / factorial(2 * i + 3) for i in range(17)])


def _trig(x, a):
    """Stable basis of span(1, x, cos(ax), sin(ax)) and its derivatives."""
    x, a = np.broadcast_arrays(x, a)
    angle = a * x
    zero = np.zeros_like(x)
    one = np.ones_like(x)
    p = x * np.sinc(angle / np.pi)
    q = 0.5 * (x * np.sinc(angle / (2 * np.pi))) ** 2
    r = x**3 * np.polynomial.polynomial.polyval(angle**2, _SINE_REMAINDER)
    return (
        np.stack((one, x, q, r), axis=-1),
        np.stack((zero, one, p, q), axis=-1),
        np.stack((zero, zero, np.cos(angle), p), axis=-1),
    )


def _transform(angle):
    values, derivatives, _ = _trig(np.array([0.0, 1.0]), angle)
    C = np.stack(
        (values[..., 0, :], derivatives[..., 0, :], values[..., 1, :], derivatives[..., 1, :]),
        axis=-2,
    )
    return np.linalg.solve(C, np.broadcast_to(_EYE, C.shape))


@lru_cache(maxsize=128)
def _cardinal(angle: float):
    return _transform(angle)


def hermite_basis(x, angle):
    # A cubic cannot represent the displacement of a rigidly rotating
    # ellipse. Interpolate in the exact generating space on curved elements.
    if not np.any(angle):
        return _HERMITE(x), _HERMITE(x, 1), _HERMITE(x, 2)
    mapping = _transform(angle) if np.ndim(angle) else _cardinal(float(angle))
    phi, d, dd = (a @ mapping for a in _trig(x, angle))
    # Exact endpoints prevent roundoff leakage from a neighboring slope.
    for edge in (0, 1):
        hit = (x == edge)[..., None]
        phi = np.where(hit, _EYE[2 * edge], phi)
        d = np.where(hit, _EYE[2 * edge + 1], d)
    return phi, d, dd


def interpolate(part: Shell, element, local):
    """Map two nodes to values, first and second arc-length derivatives.

    Local coordinates lie between zero and one in each element. Six nodal
    unknowns are axial displacement, slope along the tangent, radial
    displacement, slope along the normal, azimuthal displacement and
    azimuthal slope. Slopes are derivatives of the physical displacement
    vector resolved at the node. The tangent/normal basis makes prescribed
    end rotations independent of the meridian angle.
    """
    n = part.elements
    element = np.asarray(element)
    local = np.asarray(local)
    u = part._parameter(element, local)
    indices = element[..., None] + [0, 1]
    nodes = part.stations[indices]
    delta = nodes[..., 1] - nodes[..., 0]
    profile = meridian(part.surface, u)
    ends = meridian(part.surface, nodes)
    tangent = profile.tangent
    reference = np.stack(
        (profile.radius, tangent[..., 0], tangent[..., 1], profile.curvature[..., 0]), axis=-1
    )
    # Convert arc slopes to derivatives with respect to the element parameter.
    nodal = np.zeros(element.shape + (4, 3, 12))
    for end in (0, 1):
        origin = 6 * end
        for j in range(3):
            nodal[..., 2 * end, j, origin + 2 * j] = 1.0
        slope = nodal[..., 2 * end + 1, :, :]
        slope[..., :2, origin + 1] = ends.tangent[..., end, :]
        slope[..., :2, origin + 3] = ends.normal[..., end, :]
        slope[..., 2, origin + 5] = 1.0
        slope *= (ends.speed[..., end] * delta)[..., None, None]

    angle = _sweep_angle(part.surface)
    phi, first, second = hermite_basis(
        local, angle / n if part.cluster is None else angle * delta[..., None]
    )
    # d²u/ds² = (u'' - u' J'/J) / J² with J the local arc speed.
    log_speed = (
        delta[..., None]
        * (profile.x_u * profile.x_uu + profile.radius_u * profile.radius_uu)
        / profile.speed**2
    )
    jac = profile.speed * delta[..., None]
    shape = np.empty(u.shape + (3, 4))
    shape[..., 0, :] = phi
    shape[..., 1, :] = first / jac[..., None]
    shape[..., 2, :] = (second - first * log_speed[..., None]) / jac[..., None] ** 2
    operator = np.einsum("...qik,...kjl->...qijl", shape, nodal)
    return reference, operator, jac


@dataclass(frozen=True, slots=True, eq=False)
class Mesh:
    assembly: Drawing
    quadrature: int
    shape: FloatArray
    reference: FloatArray
    graded_reference: FloatArray
    weights: FloatArray
    abd: FloatArray
    thermal: FloatArray
    has_thermal: bool
    indices: np.ndarray
    translations: np.ndarray
    azimuthal: np.ndarray
    spans: dict[str, slice]
    nodes: FloatArray
    joints: Joints | None

    @property
    def size(self) -> int:
        return len(self.azimuthal)


def connectivity(elements, spans):
    """Two additional unknowns at each interface, in a local sorted numbering.

    Translations and the meridional rotation parameter remain
    common. The tangential and azimuthal derivatives can jump independently.
    On a joint the eight entries are x, t-, t+, r, n, theta, a-, a+.
    """
    special = np.zeros(elements + 1, dtype=bool)
    for span in spans.values():
        if span.start:
            special[span.start] = True
    offset = np.r_[0, np.cumsum(6 + 2 * special[:-1])]
    incoming = offset[:, None] + np.arange(6)
    outgoing = incoming.copy()
    incoming[special] += np.array([0, 0, 1, 1, 1, 1])
    outgoing[special] += np.array([0, 1, 1, 1, 1, 2])
    indices = np.column_stack((outgoing[:-1], incoming[1:]))
    azimuthal = np.zeros(offset[-1] + 6, dtype=bool)
    azimuthal[indices[:, [4, 5, 10, 11]]] = True
    return indices, incoming[:, ::2], azimuthal


def section_data(assembly: Drawing) -> tuple[FloatArray, FloatArray, bool]:
    """Update the constitutive data without rebuilding the integration geometry."""
    matrices = []
    offsets = []
    has_thermal = True
    for name, part in assembly.parts.items():
        section = part.section
        try:
            np.linalg.cholesky(section.abd)
        except np.linalg.LinAlgError as exc:
            raise ValueError(f"{name!r} requires a positive definite elastic ABD.") from exc
        n = part.elements
        matrices.append(np.broadcast_to(section.abd, (n, 6, 6)))
        has_thermal = (
            has_thermal
            and section.thermal is not None
            and all(b.section.thermal is not None for b in part.regions)
        )
        thermal = (
            np.zeros(6) if section.thermal is None else section.thermal.equivalent_load(1.0)[:6]
        )
        offsets.append(np.broadcast_to(thermal, (n, 6)))
    return np.concatenate(matrices), np.concatenate(offsets), has_thermal


def discretize(assembly: Drawing, quadrature: int) -> Mesh:
    """Prepare the integration points and station lookup once per drawing."""
    if isinstance(quadrature, bool) or not isinstance(quadrature, int) or not 4 <= quadrature <= 16:
        raise ValueError("Use an integer quadrature order between 4 and 16.")
    g, w = roots_legendre(quadrature)
    shapes = []
    references = []
    axial = []
    weights = []
    nodes = []
    spans = {}
    pos = 0
    for name, part in assembly.parts.items():
        n = part.elements
        spans[name] = slice(pos, pos + n)
        reference, shape, jac = interpolate(part, np.arange(n), (1 + g) / 2)
        # Work per radian. Resultant end loads are divided by 2 pi.
        weights.append(jac * reference[..., 0] * w / 2)
        if assembly.pressure_offset:
            # A fifth component selects the parallel-surface potential.
            # Keep the ordinary 4-component kernel free of that cost.
            z = np.full_like(reference[..., :1], assembly.pressure_offset)
            reference = np.concatenate((reference, z), axis=-1)
        references.append(reference)
        u = part._parameter(np.arange(n), (1 + g) / 2)
        axial.append(assembly.at(name, u=u).x)
        shapes.append(shape)
        profile = assembly.at(name, u=part.stations)
        points = np.stack(
            (profile.x, profile.radius, *np.moveaxis(profile.tangent, -1, 0)), axis=-1
        )
        nodes.append(points[1:] if pos else points)
        pos += n
    indices, translations, azimuthal = connectivity(pos, spans)
    locations = np.concatenate(nodes)
    abd, thermal, has_thermal = section_data(assembly)
    common = np.concatenate(references)
    return Mesh(
        assembly,
        quadrature,
        np.concatenate(shapes),
        common,
        np.concatenate((common, np.concatenate(axial)[..., None]), axis=-1),
        np.concatenate(weights),
        abd,
        thermal,
        has_thermal,
        indices,
        translations,
        azimuthal,
        spans,
        locations,
        Joints.build(locations, spans),
    )
