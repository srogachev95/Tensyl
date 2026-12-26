"""Separate the outward Design 1 load discrepancy from numerical resolution.

NASA/TM-2010-216876, §§2 and 6, Tables 2.1 and 6.2. The published values
do not supply field data. Changing a term in the second variation tests
sensitivity of this pencil only. No change is attributed to STAGS.
"""

from dataclasses import asdict, replace

import numpy as np

from .cylinder import Cylinder
from .pencil import Case, apply_band, modes
from .study import CHECK, SIDES, emit, solve

REFERENCE = {"inward": 2693, "outward": 4077}


def sections(side):
    """Integrate the skin, webs and offset solid strip about the skin middle."""
    E, nu = 11e6, 0.33
    t, height, gauge = 0.1, 1.3, 0.325
    sign = 1 if side == "outward" else -1
    G = E / (2 * (1 + nu))
    Q = E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])

    def plate(h, z):
        return np.kron([[h, h * z], [h * z, h * z * z + h**3 / 12]], Q)

    panel = plate(t, 0)
    h, z = height - t, sign * height / 2
    for i, pitch in enumerate((3, 7)):
        ix = np.ix_([i, i + 3], [i, i + 3])
        panel[ix] += E * h * t / pitch * np.array([[1, z], [z, z * z + h * h / 12]])
        # Twist uses engineering curvature. Each web sees half that rate.
        panel[5, 5] += G * h * t**3 / (12 * pitch)
    return np.stack((panel, plate(gauge, sign * (gauge - t) / 2)))


def quotient(family, v, stress):
    elastic = v @ apply_band(family.K, v)
    geometric = v @ apply_band(family.geometric(stress), v)
    return geometric / elastic


def changed(state, stress):
    """Apply the changed geometric operator to the same vector, then all families."""
    k = state.metrics["phase"]
    work = quotient(state.families[k], state.vectors[k][0], stress)
    loads, errors = [], []
    for family in state.families:
        load, _, residual = modes(family.K, family.geometric(stress))
        loads.append(1000 * load[0])
        errors.append(residual)
    return dict(
        fixed_kip=-1000 / work if work < 0 else None,
        families=loads,
        phase=int(np.argmin(loads)),
        kip=min(loads),
        residual=max(errors),
    )


def compare(case):
    if case != Case(case.side, elements=case.elements):
        raise ValueError("Use the nominal Design 1 land.")
    barrel = Cylinder(case)
    expected = sections(case.side)
    if not np.allclose(barrel.abd, expected, rtol=1e-12, atol=1e-9):
        raise ArithmeticError("The independently integrated section differs.")
    state = solve(barrel, CHECK)
    zero = state.families[0]
    theta = zero.theta
    stress = barrel.stress(state.q, zero.phi, theta)
    k = state.metrics["phase"]
    mode = state.vectors[k][0]
    family = state.families[k]
    full = quotient(family, mode, stress)
    component = {}
    for i, label in enumerate(("N11", "N22", "N12", "M11", "M22", "M12")):
        keep = np.zeros_like(stress)
        keep[:, :, i] = stress[:, :, i]
        component[label] = quotient(family, mode, keep) / full
    if abs(sum(component.values()) - 1) > 1e-8 or abs(1000 / full + state.metrics["kip"]) > 1e-5:
        raise ArithmeticError("The six contributions must recover the original load.")
    variations = {}
    for label, indices in (("omit_moments", slice(3, 6)), ("omit_hoop", 1), ("omit_shear", 2)):
        trial = stress.copy()
        trial[:, :, indices] = 0
        variations[label] = changed(state, trial)
    # Retain the exact cut force and the share carried by each material.
    # Compare with a second control that retains only the total force.
    trial = stress.copy()
    on_land = abs(theta) < barrel.edge
    axial = stress[:, :, 0]
    for mask in (on_land, ~on_land):
        w = zero.weights[mask]
        trial[:, :, 0, mask] = ((axial[:, :, mask] @ w) / w.sum())[:, :, None]
    variations["region_N11"] = changed(state, trial)
    land = np.zeros_like(stress)
    land[:, :, 0, on_land] = axial[:, :, on_land]
    share = quotient(family, mode, land) / full
    trial[:, :, 0] = (axial @ zero.weights)[:, :, None]
    if not np.allclose(trial[:, :, 0] @ zero.weights, axial @ zero.weights, rtol=1e-12):
        raise ArithmeticError("Averaging changed the axial force.")
    variations["average_N11"] = changed(state, trial)
    offset = {}
    for e in (0.5, 1.0):
        other = Cylinder(replace(case, eccentricity=e))
        offset[str(e)] = solve(other, CHECK).metrics
    center = barrel.stress(state.q, zero.at(np.array([0.0])), np.array([0.0]), True)[0, 0, :, 0]
    return dict(
        **asdict(case),
        source_kip=REFERENCE[case.side],
        difference_pct=100 * (state.metrics["kip"] / REFERENCE[case.side] - 1),
        abd=expected.tolist(),
        nominal=state.metrics,
        center=center.tolist(),
        land_N11_fraction=share,
        work_fraction=component,
        change=variations,
        offset=offset,
    )


if __name__ == "__main__":
    for elements in (24, 48):
        for side in SIDES:
            emit(**compare(Case(side, elements=elements)))
