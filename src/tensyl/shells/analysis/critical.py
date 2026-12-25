"""Sensitivities of a single, isolated nonzero-order elastic bifurcation."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import TYPE_CHECKING

import numpy as np
from scipy.linalg import eig_banded

from tensyl.shells.analysis._modal_gradient import element_work, work_gradient
from tensyl.shells.analysis._sensitivity import System
from tensyl.shells.analysis.sensitivity import _solve
from tensyl.shells.analysis.stability import _combine
from tensyl.shells.analysis.variable import bind
from tensyl.shells.system._band import multiply
from tensyl.shells.system._fourier import FourierTangent

if TYPE_CHECKING:
    import polars as pl

_ACTIONS = ("pressure", "pressure_gradient", "axial_force", "extension", "delta_temperature")


@dataclass(frozen=True, slots=True)
class CriticalSensitivity:
    """Derivative of the load multiplier on one converged mode branch.

    factor is a Rayleigh secant interpolation within bracket. slope is
    the derivative of modal work against the path factor. slope_error
    compares it with the bracket secant. separation is the next scaled
    eigenvalue divided by the work scale spanned by this bracket.
    """

    order: int
    factor: float
    bracket: tuple[float, float]
    slope: float
    slope_error: float
    separation: float
    residual: float
    inputs: Mapping[str, float]
    gradient: Mapping[str, float]

    def table(self) -> pl.DataFrame:
        """One signed factor derivative per variable, with isolation diagnostics."""
        import polars as pl

        return pl.DataFrame(
            {
                "variable": list(self.gradient),
                "input": list(self.inputs.values()),
                "derivative": list(self.gradient.values()),
                "order": self.order,
                "factor": self.factor,
                "lower": self.bracket[0],
                "upper": self.bracket[1],
                "slope": self.slope,
                "slope_error": self.slope_error,
                "separation": self.separation,
                "residual": self.residual,
            }
        )


def _isolate(scan):
    if scan.upper_state is None or len(scan.modes) != 1 or not scan.order:
        raise ValueError("Resolve a single isolated nonzero Fourier order before differentiation.")
    if not scan.upper_state.positive_definite:
        raise ValueError("Order-zero equilibrium must remain regular at the crossing.")
    mode = scan.modes[0]
    n = mode.order
    low = FourierTangent(scan.lower_state)
    hi = FourierTangent(scan.upper_state)
    a, b = low.band(n), hi.band(n)
    v = mode._amplitude.copy()
    v[hi.constraints(n).fixed] = 0.0
    wa = float(np.vdot(v, multiply(a, v)).real)
    wb = float(np.vdot(v, multiply(b, v)).real)
    if not wa > 0.0 > wb:
        raise ArithmeticError("Mode does not straddle zero work.")
    # Scaling is fixed at the stable side, as in the sign witness. Count
    # the two smallest eigenvalues over the complex space, so a sine /
    # cosine pair induced by rotation is a single family.
    scale = 1 / np.sqrt(a[0].real)
    for i, row in enumerate(b):
        k = len(scale) - i
        row[:k] *= scale[i:] * scale[:k]
    values = eig_banded(
        b, lower=True, select="i", select_range=(0, 1), eigvals_only=True, check_finite=False
    )
    gap = float(values[1] / (mode.lower_work - mode.upper_work))
    if not gap > 1.0:
        raise ArithmeticError(
            "A second mode is too close within this bracket. Refine or resolve a cluster."
        )
    factor = scan.lower + (scan.upper - scan.lower) * (wa / (wa - wb))
    return factor, gap, (wb - wa) / (scan.upper - scan.lower)


def critical(scan, *, wrt):
    """Differentiate W(q,x)=v* K_n(q,x) v=0 on the updated preload branch.

    At a simple zero, the terms containing the derivative of v vanish
    by Hermitian symmetry. Use the constrained equilibrium adjoint to
    eliminate q_x, and divide by the full derivative along the load path.
    """
    factor, gap, secant = _isolate(scan)
    mode = scan.modes[0]
    base = scan.lower_state.model
    case = _combine(scan.preload, scan.increment, factor)
    s = base.solve(case, initial=scan.lower_state, tolerance=scan.tolerance)
    if not s.positive_definite:
        raise ArithmeticError("The axisymmetric equilibrium lost regularity inside the bracket.")
    system = System(s)
    dims = base.dimensions
    names = dict(dims)
    available = system.keys()
    for prefix, loads in (("preload", scan.preload), ("increment", scan.increment)):
        for key in _ACTIONS:
            if key in available:
                names[f"{prefix}.{key}"] = getattr(loads, key)
    keys, variations = bind(wrt, names, dims, base)
    gradient_load = bool(case.pressure_gradient or scan.increment.pressure_gradient) or any(
        key in keys for key in ("preload.pressure_gradient", "increment.pressure_gradient")
    )
    _, G, dC, dT, dp = work_gradient(s, mode.order, mode._amplitude, gradient=gradient_load)
    imposed = G[-6]
    G[system.band.fixed] = 0.0
    z, residual = _solve(s._tangent, G[:, None])
    z = z[:, 0]
    m = system.mesh
    direct = {
        "pressure": dp[0] if gradient_load else dp,
        "delta_temperature": np.sum(dT * m.thermal),
        "axial_force": 0.0,
        "extension": imposed,
    }
    if gradient_load:
        direct["pressure_gradient"] = dp[1]
    load_derivatives = {}
    for name in _ACTIONS:
        if name in available and name in direct:
            load_derivatives[name] = direct[name] - z @ system.partial(name, None)
    slope = float(
        sum(value * getattr(scan.increment, key) for key, value in load_derivatives.items())
    )
    slope_error = abs(slope / secant - 1.0)
    if not slope < 0.0 or not np.isfinite(slope_error) or slope_error > 0.01:
        raise ArithmeticError(
            "Unresolved work slope. Refine the bracket and check the equilibrium path."
        )
    derivatives = {}
    gradient = {}
    for key in keys:
        if key in variations:
            variable = variations[key]
            a, b = system.nearby(variable)
            wa = element_work(a.state, mode.order, mode._amplitude)[0]
            wb = element_work(b.state, mode.order, mode._amplitude)[0]
            total = (wb - wa - z @ (b.balance() - a.balance())) / (2 * variable.step)
        elif key in dims:
            part, _, dim = key.rpartition(".")
            if part not in derivatives:
                derivatives[part] = base.assembly.parts[part].section.derivatives()
            d = derivatives[part][dim]
            span = m.spans[part]
            w = np.sum(dC[span] * d.abd)
            if d.thermal is not None:
                w += case.delta_temperature * np.sum(dT[span] * d.thermal)
            total = w - z @ system.partial(key, d)
        else:
            prefix, action = key.split(".")
            total = load_derivatives[action] * (1.0 if prefix == "preload" else factor)
        gradient[key] = float(-total / slope)
    if not np.isfinite(list(gradient.values())).all():
        raise ArithmeticError("Non-finite critical factor derivative.")
    return CriticalSensitivity(
        mode.order,
        factor,
        (scan.lower, scan.upper),
        slope,
        slope_error,
        gap,
        residual,
        MappingProxyType({key: names[key] for key in keys}),
        MappingProxyType(gradient),
    )
