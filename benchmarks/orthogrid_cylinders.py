"""Uniform acreage check against NASA/TM-2010-216876, sections 2, 5 and 6.

Lengths in inches, forces in lbf, reported compression in kip. Run from
the root with uv run --extra solver python benchmarks/orthogrid_cylinders.py.
The small reference pencil is a verification calculation for these straight,
unpressurized cylinders with one uniform section and clamped cuts.
"""

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import bisect
from scipy.special import roots_legendre

import tensyl as ts
from tensyl.shells.element import kernel
from tensyl.shells.system import fourier as fourier_ops
from tensyl.shells.system.band import Band

# Thornburgh and Hilburger (2010), Table 2.1. All three have web widths
# equal to the skin gauge. Columns are t, H, ring pitch and stringer pitch.
DIMENSIONS = ((0.10, 1.30, 7.0, 3.0), (0.14, 1.50, 7.0, 4.0), (0.06, 0.70, 9.0, 3.0))
# Tables 2.1 and 6.2, uniform cylinders without any weld lands.
STAGS = {"inward": (3034, 4898, 698), "outward": (4429, 7079, 932)}
METAL = ts.IsotropicMaterial(E=11.0e6, nu=0.33, density=0.098)
# Clamped loaded cut with a single uniform translation. caps keeps axial
# perturbations planar. At zero pressure there is no cap thrust.
INCREMENT = ts.Case(name="compression", caps=True, axial_force=-1.0e6)
ORDERS = tuple(range(61))


def land(gauge, side, *, thickness=0.325, eccentricity=0.0):
    """0.325 in land, flush with the smooth face. See sections 2 and 6."""
    offset = (thickness - gauge) * (0.5 - eccentricity) * (1 if side == "inward" else -1)
    return ts.prepare(ts.Skin(material=METAL, thickness=thickness, offset=-offset))


def model(design, side, *, elements=90, ends=False, rotation=True):
    """Reproduce the outer skin radius for both rib placements.

    ends adds two illustrative end bands only. The paper adds axial
    weld lands and discrete ribs as well in the detailed comparison.
    """
    t, h, p, q = DIMENSIONS[design - 1]
    wall = ts.Orthogrid(
        skin_thickness=t,
        total_height=h,
        material=METAL,
        side=side,
        stringers=ts.Ribs(width=t, pitch=q),
        rings=ts.Ribs(width=t, pitch=p),
    )
    radius = 108.0 - t / 2
    panel = ts.Shell(
        surface=ts.Cylinder(radius, 158 if ends else 162),
        section=ts.prepare(wall),
        elements=elements,
    )
    if ends:
        band = ts.Shell(
            surface=ts.Cylinder(radius, 2), section=land(t, side), elements=max(4, elements // 36)
        )
        parts = {"left": band, "wall": panel, "right": band}
    else:
        parts = {"wall": panel}
    return ts.Assembly(parts).prepare(
        start=ts.Edge(axial=True, radial=True, rotation=rotation, circumferential=True),
        end=ts.Edge(radial=True, rotation=rotation, circumferential=True),
    )


def _reference_pencil(cylinder):
    """Form K0 + factor G from the linear pre-stress at every Gauss point.

    Evaluate the second variation of the frozen linear resultant times the
    change of metric and curvature at the reference configuration. Setting
    the material matrix to zero and offset to minus the resultant in the
    energy kernel leaves just this term. No contact, pressure or joint terms.
    """
    if tuple(cylinder.assembly.parts) != ("wall",):
        raise ValueError("The reference pencil needs one uniform wall.")
    m = cylinder._mesh
    e, q = m.weights.shape
    local = (roots_legendre(q)[0] + 1) / 2
    u = (np.arange(e)[:, None] + local[None, :]) / e
    prebuckling = cylinder.solve(INCREMENT, geometry="linear").at("wall", u=u)
    stress = np.concatenate((prebuckling.membrane_force, prebuckling.moment), axis=-1)
    blocks = kernel.modal_coefficients(
        np.zeros((e * q, 12)),
        m.shape.reshape(e * q, 1, 3, 3, 12),
        m.reference.reshape(e * q, 1, 4),
        m.weights.reshape(e * q, 1),
        np.zeros((e * q, 6, 6)),
        -stress.reshape(e * q, 6),
        np.zeros(e * q),
    )
    blocks = blocks.reshape(e, q, 5, 12, 12).sum(axis=1)
    raw = Band(m.indices, m.size, np.empty(0, int))
    kg = np.stack([raw.assemble(blocks[:, i]) for i in range(5)])
    ke = fourier_ops.polynomial(cylinder, np.zeros(m.size), INCREMENT, 0.0)
    return ke, kg


def _pair(band, force, conditions):
    """Dense, independent generalized eigenpair check at one order only."""

    def square(matrix):
        a = fourier_ops.real_band(matrix, 10, conditions)
        k = np.diag(a[0])
        for j in range(1, len(a)):
            v = np.diag(a[j, :-j], j)
            k += v + v.T
        return k

    A = square(fourier_ops.real_coefficients(band))
    B = square(fourier_ops.real_coefficients(-force))
    B[conditions.fixed, conditions.fixed] = 0.0
    roots, vectors = eigh(B, A, subset_by_index=[len(B) - 2, len(B) - 1])
    return [
        (1000 / val, half_waves(radial))
        for val, radial in zip(roots[::-1], vectors[2::6, ::-1].T, strict=True)
    ]


def half_waves(radial):
    """Count axial sign lobes above 0.1% of peak in the dominant radial phase."""
    v = (radial / radial[np.argmax(abs(radial))]).real
    a = v[abs(v) > 1.0e-3]
    return 1 + int(np.sum(a[:-1] * a[1:] < 0))


def linear_reference(cylinder, *, pair=False):
    """First loss among orders 0 to 60, on the fixed reference geometry.

    K0 is positive. Each trial vector's work is affine in load, so the
    set of positive-definite factors from zero is an interval.
    """
    ke, kg = _reference_pencil(cylinder)
    trial = fourier_ops.FourierTangent(cylinder.solve(ts.Case(name="reference", caps=True)))

    def signed(factor):
        trial.coefficients = ke + factor * kg
        return -1.0 if trial.unstable(ORDERS) else 1.0

    factor = bisect(signed, 0.0, 9.0, xtol=1.0e-7)
    signed(factor + 2.0e-7)
    return (
        1000 * factor,
        trial.unstable(ORDERS),
        _pair(ke, kg, trial.constraints(10)) if pair else None,
    )


def updated(cylinder):
    return cylinder.buckling(
        INCREMENT, orders=ORDERS, max_factor=8.0, intervals=16, rtol=2.0e-5, tolerance=2.0e-9
    )


if __name__ == "__main__":
    for design in (1, 2, 3):
        for side, reference in STAGS.items():
            case = model(design, side)
            force, orders, pair = linear_reference(case, pair=design == 1)
            print(
                design,
                side,
                "STAGS",
                reference[design - 1],
                "reference",
                round(force, 3),
                orders,
                pair,
            )
            for elements in (90, 180):
                state = updated(model(design, side, elements=elements))
                print(
                    "  updated",
                    elements,
                    round(state.factor * 1000, 3),
                    state.order,
                    half_waves(state.modes[0].shape[:, 1]),
                    np.round(state.modes[0].resolution()[0].p_over_response, 3),
                )
            if design == 1:
                for label, params in [
                    ("end bands", dict(ends=True)),
                    ("released", dict(rotation=False)),
                ]:
                    state = updated(model(design, side, **params))
                    print(label, round(state.factor * 1000, 3), state.order)
