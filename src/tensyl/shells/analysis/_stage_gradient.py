"""Fixed-space implicit derivatives for a graph with slip and pressure work."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from scipy.sparse.linalg import splu

from tensyl.shells.analysis.sensitivity import Linearization
from tensyl.shells.drawing.fluids import Pressure
from tensyl.shells.results.probe import Probe
from tensyl.walls.state import _readonly


def _trial(state, model, q):
    """Evaluate residual and probe kinematics without re-equilibrating a neighbor."""
    case = state.case
    linear = state.geometry == "linear"
    applied = model._applied(case, state.loads)
    e = model._evaluate(np.zeros_like(q) if linear else q, case, applied, linear=linear)
    if linear:
        raw = (e.mapping.derivative() @ q.ravel()).reshape(-1, model.width)
        e.mapping.local = raw[model._mesh.indices]
        e.residual += e.tangent @ q.ravel()
    return replace(state, model=model, q=q, evaluation=e)


def _parameters(state):
    """Prescribed actions vary independently at fixed mesh, closures and pad locations."""
    values = {}
    if state.model._mesh.has_thermal:
        values["delta_temperature"] = state.case.delta_temperature
    for i in range(len(state.loads)):
        values[f"load.{i}.scale"] = 1.0
    for name, fluid in state.case.cavities.items():
        if isinstance(fluid, Pressure):
            if fluid.profile is not None:
                continue
            value = fluid.pressure
        elif isinstance(fluid, (int, float)):
            value = fluid
        else:
            continue
        values[f"cavities.{name}.pressure"] = value
        if len(state.model.assembly.cavities) == 1:
            values["pressure"] = value - state.case.ambient_pressure
    return values


def _perturb(state, key, delta):
    if key.startswith("load."):
        i = int(key.split(".")[1])
        loads = list(state.loads)
        action = loads[i]
        loads[i] = replace(
            action,
            **{
                k: getattr(action, k) * (1 + delta)
                for k in ("axial", "radial", "circumferential", "rotation")
            },
        )
        return replace(state, loads=tuple(loads))
    case = state.case
    if key == "delta_temperature":
        return replace(state, case=replace(case, delta_temperature=case.delta_temperature + delta))
    fluids = dict(case.cavities)
    name = next(iter(fluids)) if key == "pressure" else key[len("cavities.") : -len(".pressure")]
    fluid = fluids[name]
    fluids[name] = (
        replace(fluid, pressure=fluid.pressure + delta)
        if isinstance(fluid, Pressure)
        else fluid + delta
    )
    return replace(state, case=replace(case, cavities=fluids))


def linearize(state, probes, wrt, step):
    """Solve R_q dq/dx = -R_x with the installed tangent and fixed constraints.

    Center the partial derivatives of the full assembled residual and
    scalar readings. This includes motion of the pad edges and the
    inventory constraint without differentiating a nonlinear iteration.
    A discrete change in section at a fixed probe invalidates its derivative.
    """
    model = state.model
    if model.restraint is not None:
        raise ValueError("Differentiate the installed model before extraction.")
    if state.convergence and not state.convergence.resolved:
        raise ValueError("Resolve the equilibrium harmonics before computing sensitivities.")
    if not probes or not all(isinstance(p, Probe) for p in probes.values()):
        raise ValueError("Supply named stationary Probe objects.")
    dims = model.dimensions
    parameters = {**dims, **_parameters(state)}
    keys = tuple(dims if wrt is None else (wrt,) if isinstance(wrt, str) else wrt)
    if not keys or len(set(keys)) != len(keys) or not set(keys) <= parameters.keys():
        raise ValueError(f"Choose distinct variables from {tuple(parameters)}.")
    if not 0 < step < 1:
        raise ValueError("Use a relative derivative step between zero and one.")
    T, _ = model.coordinates.restriction(model.space.constraints, model.boundary.check(state.case))
    tangent = (T.T @ state.evaluation.tangent @ T).tocsc()
    lu = splu(tangent)
    values = np.array([p(state) for p in probes.values()])
    jac = np.empty((len(values), len(keys)))
    direct = np.empty_like(jac)
    error = 0.0

    def read(s):
        return np.array([p(s) for p in probes.values()])

    for j, key in enumerate(keys):
        x = parameters[key]
        h = step * (
            abs(x)
            or (
                1.0
                if key not in dims or key.endswith(".angle")
                else np.max(model._mesh.nodes[:, 1]) * 1e-3
            )
        )
        if key in dims:
            minus, plus = [model.resize({key: x + sign * h}) for sign in (-1, 1)]
            left = right = state
        else:
            minus = plus = model
            left, right = (_perturb(state, key, sign * h) for sign in (-1, 1))
        if minus.width != model.width or plus.width != model.width:
            raise ValueError("Enrichment topology changed across the derivative step.")
        for p in probes.values():

            def location(m, p=p):
                part = m.assembly.parts[p.part]
                r = m.assembly.at(p.part, u=p.u).radius
                return tuple(
                    b.name
                    for b in part.regions
                    if b.start <= p.u <= b.end and b.contains(r, p.theta)
                )

            if location(minus) != location(plus):
                raise ValueError(f"A moving region edge crosses {p!r}.")
        a, b = _trial(left, minus, state.q), _trial(right, plus, state.q)
        direct[:, j] = (read(b) - read(a)) / (2 * h)
        rhs = T.T @ (a.evaluation.residual - b.evaluation.residual) / 2
        delta = lu.solve(rhs)
        error = max(
            error,
            float(
                np.linalg.norm(tangent @ delta - rhs)
                / max(np.linalg.norm(rhs), np.finfo(float).tiny)
            ),
        )
        dq = (T @ delta).reshape(state.q.shape)
        jac[:, j] = (
            read(_trial(right, plus, state.q + dq)) - read(_trial(left, minus, state.q - dq))
        ) / (2 * h)
    if not np.isfinite(jac).all() or error > 1.0e-6:
        raise ArithmeticError("Unresolved sensitivity solve.")
    return Linearization(
        state.case.name,
        tuple(probes),
        keys,
        "direct",
        error,
        state.positive_definite,
        _readonly(np.array([parameters[k] for k in keys])),
        _readonly(values),
        _readonly(direct),
        _readonly(jac - direct),
        _readonly(jac),
    )
