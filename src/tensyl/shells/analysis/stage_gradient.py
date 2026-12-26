"""Fixed-space implicit derivatives for a graph with slip and pressure work."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from scipy.sparse.linalg import splu

from tensyl.shells.analysis._batch_probe import locate
from tensyl.shells.analysis._probe_gradient import ring_reading
from tensyl.shells.analysis.sensitivity import Linearization, direction
from tensyl.shells.drawing.fluids import Pressure
from tensyl.shells.results.probe import Probe
from tensyl.wall.state import _readonly


def _trial(state, model, q):
    """Evaluate residual and probe kinematics without re-equilibrating a neighbor."""
    case = state.case
    linear = state.geometry == "linear"
    model.boundary.check(case)
    applied = model._applied(case, state.loads)
    e = model._evaluate(np.zeros_like(q) if linear else q, case, applied, linear=linear)
    if linear:
        raw = (e.mapping.derivative() @ q.ravel()).reshape(-1, model.width)
        e.mapping.local = raw[model._mesh.indices]
        e.residual += e.tangent @ q.ravel()
    return replace(state, model=model, q=q, evaluation=e)


def _aligned(state, model):
    rotation = model.space.alignment(state.model.space)
    if rotation is None:
        sample = _trial(state, model, state.q)
        return sample, sample.evaluation.residual
    sample = _trial(state, model, state.q @ rotation.T)
    residual = sample.evaluation.residual.reshape(-1, model.width)
    return sample, (residual @ rotation).ravel()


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


def _probe_rows(state, probes, T):
    mapping = state.evaluation.mapping
    points = locate(state.model, probes, lands=state.model.assembly.parts)
    rows = [ring_reading(point, state, mapping) for point in points.values()]
    values, gradients = zip(*rows, strict=True)
    J = mapping.derivative() @ T
    return np.array(values), np.array(gradients) @ J


def _redistribution(tangent, G, R, method):
    """The derivative of follower pressure need not be symmetric."""
    adjoint = method == "adjoint"
    rhs = G.T if adjoint else -R
    lu = splu(tangent)
    x = lu.solve(rhs, trans="T" if adjoint else "N")
    error = (tangent.T if adjoint else tangent) @ x - rhs
    norm = np.linalg.norm(rhs, axis=0)
    residual = float(np.max(np.linalg.norm(error, axis=0) / np.where(norm > 0, norm, 1.0)))
    correction = -x.T @ R if adjoint else G @ x
    return correction, residual


def linearize(state, probes, wrt, step, method):
    """Solve R_q dq/dx = -R_x with the installed tangent and fixed constraints.

    Center the partial derivatives of the full assembled residual and
    scalar readings. This includes motion of the pad edges and the
    wet boundary at fixed level without differentiating a nonlinear iteration.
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
    method = direction(method, len(probes), len(keys))
    values, G = _probe_rows(state, probes, T)
    direct = np.empty((len(values), len(keys)))
    R = np.empty((T.shape[1], len(keys)))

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
        a, ra = _aligned(left, minus)
        b, rb = _aligned(right, plus)
        direct[:, j] = (read(b) - read(a)) / (2 * h)
        R[:, j] = T.T @ (rb - ra) / (2 * h)
    correction, error = _redistribution(tangent, G, R, method)
    jac = direct + correction
    if not np.isfinite(jac).all() or not np.isfinite(error) or error > 1.0e-6:
        raise ArithmeticError("Unresolved sensitivity solve.")
    return Linearization(
        state.case.name,
        tuple(probes),
        keys,
        method,
        error,
        state.positive_definite,
        _readonly(np.array([parameters[k] for k in keys])),
        _readonly(values),
        _readonly(direct),
        _readonly(correction),
        _readonly(jac),
    )
