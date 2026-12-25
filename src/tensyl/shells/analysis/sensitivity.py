"""Implicit sensitivities of fixed-station responses at a single equilibrium."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from tensyl.core.typing import FloatArray
from tensyl.shells.analysis._batch_probe import locate
from tensyl.shells.analysis._probe_gradient import reading
from tensyl.shells.analysis._sensitivity import System
from tensyl.shells.analysis.variable import bind
from tensyl.shells.system._band import multiply, solve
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


def _perturb(system, variable, locations):
    """Center both partials on the same physical neighbors, before redistribution."""
    a, b = system.nearby(variable)
    direct = []
    for loc in locations.values():
        p = loc.probe
        samples = [
            s.state.at(p.part, u=p.u, theta=p.theta, side=p.side, region=p.region)
            for s in (a, b, system)
        ]
        if len({state.region for state in samples}) > 1:
            raise ValueError(f"A moving land edge crosses probe {p!r}. Check the parameter step.")
        direct.append(float(p._read(samples[1]) - p._read(samples[0])))
    return (b.balance() - a.balance()) / (2 * variable.step), np.array(direct) / (2 * variable.step)


def direction(method: str, responses: int, variables: int) -> str:
    """Choose the smaller set of right hand sides on either tangent layout."""
    if method == "auto":
        return "adjoint" if responses <= variables else "direct"
    if method not in ("adjoint", "direct"):
        raise ValueError("Choose method='auto', 'adjoint' or 'direct'.")
    return method


def linearize(state, probes, *, wrt, method):
    """Discrete tangent and adjoint identities for R(q,x)=0.

    See Giles and Pierce (2000), An introduction to the adjoint approach
    to design, section 2. Use the symmetric constrained shell Hessian,
    the actual thermal resultants and derivatives of controlled loads.
    """
    report = getattr(state, "convergence", None)
    if report and not report.resolved:
        raise ValueError("Resolve the equilibrium harmonics before computing sensitivities.")
    system = System(state)
    keys = system.keys()
    variables, variations = bind(wrt, keys, system.dimensions, state.model)
    if not probes:
        raise ValueError("Choose at least one named Probe.")
    method = direction(method, len(probes), len(variables))
    locations = locate(system.base, probes, lands={name for name, _ in system.lands})
    sections = {part: shell.section for part, shell in system.base.assembly.parts.items()}
    sections.update({f"{part}.{name}": land.section for (part, name), land in system.lands.items()})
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
    R = np.empty((system.band.size, len(variables)))
    for j, k in enumerate(variables):
        if (
            system.coupled
            and system.model.space.knots
            and k in system.dimensions
            and k.rpartition(".")[2] in ("angle", "span", "width")
            and k.count(".") == 2
        ):
            # The endpoints, the QR transform and projected actions all
            # move together. Difference the full residual at fixed DOFs.
            from types import SimpleNamespace

            h = 1e-5 * (abs(keys[k]) if not k.endswith(".angle") else 1.0)
            variations[k] = SimpleNamespace(
                step=h,
                minus=state.model.resize({k: keys[k] - h}),
                plus=state.model.resize({k: keys[k] + h}),
            )
        if k in variations:
            v = variations[k]
            if system.coupled and any(m.width != system.width for m in (v.plus, v.minus)):
                raise ValueError("Enrichment topology changed across the derivative step.")
            R[:, j], direct[:, j] = _perturb(system, v, locations)
        else:
            R[:, j] = system.partial(k, derivatives.get(k))
    G[:, system.band.fixed] = 0.0
    R[system.band.fixed] = 0.0
    rhs = G.T if method == "adjoint" else -R
    if state._tangent is None:
        from tensyl.shells.solve._krylov import Krylov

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
