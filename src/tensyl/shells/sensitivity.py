"""Implicit sensitivities of fixed-station responses at a single equilibrium."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from tensyl.core.typing import FloatArray
from tensyl.shells._band import multiply, solve
from tensyl.shells._batch_probe import locate
from tensyl.shells._probe_gradient import reading
from tensyl.shells._sensitivity import System
from tensyl.walls.state import _readonly

if TYPE_CHECKING:
    import polars as pl


@dataclass(frozen=True, slots=True, eq=False)
class Linearization:
    """A dense local response Jacobian on named axes with work split by origin."""

    case: str
    responses: tuple[str, ...]
    variables: tuple[str, ...]
    method: str
    residual: float
    positive_definite: bool | None
    inputs: FloatArray = field(repr=False)
    values: FloatArray = field(repr=False)
    direct: FloatArray = field(repr=False)
    redistribution: FloatArray = field(repr=False)
    jacobian: FloatArray = field(repr=False)

    def gradient(self, response: str) -> dict[str, float]:
        """One row as a mapping from dimension or load to signed derivative."""
        if response not in self.responses:
            raise KeyError(f"Choose a response from {self.responses}.")
        return dict(
            zip(self.variables, self.jacobian[self.responses.index(response)].tolist(), strict=True)
        )

    def table(self) -> pl.DataFrame:
        """One row per response and input with both partial and total changes."""
        import polars as pl

        n, p = len(self.responses), len(self.variables)
        return pl.DataFrame(
            {
                "case": [self.case] * (n * p),
                "response": np.repeat(self.responses, p),
                "value": np.repeat(self.values, p),
                "variable": np.tile(self.variables, n),
                "input": np.tile(self.inputs, n),
                "direct": self.direct.ravel(),
                "redistribution": self.redistribution.ravel(),
                "derivative": self.jacobian.ravel(),
                "method": [self.method] * (n * p),
                "residual": np.full(n * p, self.residual),
                "positive_definite": pl.Series(
                    [self.positive_definite] * (n * p), dtype=pl.Boolean
                ),
            }
        )


def _solve(K, rhs):
    try:
        x, _ = solve(K, rhs)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("Singular equilibrium tangent. No regular derivative.") from exc
    norm = np.max(abs(rhs), axis=0)
    error = np.column_stack([multiply(K, v) for v in x.T]) - rhs
    residual = float(np.max(np.max(abs(error), axis=0) / np.where(norm > 0.0, norm, 1.0)))
    if not np.isfinite(residual) or residual > 1.0e-6:
        raise ArithmeticError(f"Unresolved sensitivity solve, relative residual {residual:.3g}.")
    return x, residual


def linearize(state, probes, *, wrt, method):
    """Discrete tangent and adjoint identities for R(q,x)=0.

    See Giles and Pierce (2000), An introduction to the adjoint approach
    to design, section 2. Use the symmetric constrained shell Hessian,
    the actual thermal resultants and derivatives of controlled loads.
    """
    if method not in ("auto", "adjoint", "direct"):
        raise ValueError("Choose method='auto', 'adjoint' or 'direct'.")
    system = System(state)
    keys = system.keys()
    if wrt is None:
        variables = tuple(system.dimensions)
    else:
        variables = (wrt,) if isinstance(wrt, str) else tuple(wrt)
    if not variables or len(set(variables)) != len(variables) or not set(variables) <= keys.keys():
        raise ValueError(
            f"Received {variables!r}. Choose distinct variables for this case from {tuple(keys)}."
        )
    if not probes:
        raise ValueError("Choose at least one named Probe.")
    locations = locate(system.base, probes, lands=system.lands)
    sections = {part: shell.section for part, shell in system.base.assembly.parts.items()}
    sections.update({f"{part}.land": land.section for part, land in system.lands.items()})
    parts = {k.rpartition(".")[0] for k in variables if k in system.dimensions}
    derivatives = {
        f"{part}.{key}": d
        for part in parts
        if sections[part].dimensions
        for key, d in sections[part].derivatives().items()
    }
    results = [reading(loc, system, variables, derivatives) for loc in locations.values()]
    values = np.array([r[0] for r in results], dtype=float)
    direct = np.array([r[1] for r in results], dtype=float)
    G = np.array([r[2] for r in results], dtype=float)
    R = np.column_stack([system.partial(k, derivatives.get(k)) for k in variables])
    G[:, system.band.fixed] = 0.0
    R[system.band.fixed] = 0.0
    if method == "auto":
        method = "adjoint" if len(locations) <= len(variables) else "direct"
    rhs = G.T if method == "adjoint" else -R
    if state._tangent is None:
        from tensyl.shells._krylov import Krylov

        model = state.model
        operator = Krylov(
            model, state.case, state.geometry, system.layout, model._forces(state.case, state.loads)
        )
        x, residual = operator.sensitivities(state, rhs)
    else:
        x, residual = _solve(state._tangent, rhs)
    if method == "adjoint":
        z = x
        correction = -z.T @ R
    else:
        dq = x
        correction = G @ dq
    return Linearization(
        state.case.name,
        tuple(locations),
        variables,
        method,
        residual,
        state.positive_definite,
        _readonly(np.array([keys[k] for k in variables])),
        _readonly(values),
        _readonly(direct),
        _readonly(correction),
        _readonly(direct + correction),
    )
