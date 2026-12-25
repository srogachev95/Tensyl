"""Independent roots, immutable restart controls and sampled equilibrium paths."""

from __future__ import annotations

import json
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import ArpackNoConvergence, eigsh

from .mechanics import step


def _blend(a, b, t):
    return {k: (1 - t) * a.get(k, 0.0) + t * b.get(k, 0.0) for k in sorted(a.keys() | b.keys())}


def _frozen(a):
    return np.frombuffer(np.ascontiguousarray(a).tobytes(), dtype=a.dtype).reshape(a.shape)


@dataclass(frozen=True)
class Checkpoint:
    """Reduced displacement, last secant and control history of an accepted case."""

    identity: str
    name: str
    q: np.ndarray
    actions: MappingProxyType
    pressures: MappingProxyType
    temperature: str | None
    geometry: str
    direction: np.ndarray
    _record: str

    @property
    def samples(self):
        return tuple(json.loads(self._record)["history"])

    @property
    def events(self):
        return tuple(json.loads(self._record)["events"])

    def json(self):
        """Save the accepted state independently of the next trial and its solver cache."""
        return json.dumps(
            dict(
                format="tensyl.checkpoint/v2",
                drawing=self.identity,
                name=self.name,
                q=self.q.tolist(),
                direction=self.direction.tolist(),
                actions=dict(self.actions),
                pressures=dict(self.pressures),
                temperature=self.temperature,
                geometry=self.geometry,
                record=json.loads(self._record),
            ),
            allow_nan=False,
        )

    @classmethod
    def restore(cls, model, data):
        payload = json.loads(data)
        if (
            payload.get("format") != "tensyl.checkpoint/v2"
            or payload.get("drawing") != model.identity
        ):
            raise ValueError("Incompatible checkpoint.")
        q = np.asarray(payload["q"], float)
        direction = np.asarray(payload["direction"], float)
        if (
            q.shape != (model.engine.coordinates.size,)
            or direction.shape != q.shape
            or not np.isfinite([q, direction]).all()
        ):
            raise ValueError("Invalid checkpoint coordinates.")
        record = payload["record"]
        last = record["history"][-1]
        if (
            last["case"] != payload["name"]
            or last["fraction"] != 1.0
            or any(
                payload[k] != last[k] for k in ("actions", "pressures", "temperature", "geometry")
            )
        ):
            raise ValueError("Checkpoint controls differ from the accepted state.")
        return cls(
            model.identity,
            payload["name"],
            _frozen(q),
            MappingProxyType(payload["actions"]),
            MappingProxyType(payload["pressures"]),
            payload["temperature"],
            payload["geometry"],
            _frozen(direction),
            json.dumps(record, allow_nan=False),
        )


@dataclass(frozen=True)
class Result:
    """A case report, final nodal displacement and integration point outputs.

    Each row of displacement stores Cartesian displacement and its angular,
    meridian and mixed derivatives, in that order. The six resultants use
    the local section axes. Match rows of resultants and utilization to
    model.owners, model.u and model.angle. A failed interval has no checkpoint.
    """

    checkpoint: Checkpoint | None
    report: dict
    displacement: np.ndarray | None
    resultants: np.ndarray | None
    utilization: np.ndarray | None
    mode: np.ndarray | None


def spectrum(A, M, which):
    """Smallest work ratio or largest compressive direction with a residual check."""
    n = A.shape[0]
    try:
        values, vectors = eigsh(
            A,
            k=min(4, n - 1),
            M=M,
            which=which,
            tol=1e-8,
            v0=np.random.default_rng(51).normal(size=n),
            maxiter=1000,
        )
    except ArpackNoConvergence as exc:
        raise ArithmeticError("Unresolved static spectrum.") from exc
    i = np.argmin(values) if which == "SA" else np.argmax(values)
    v = vectors[:, i]
    a, b = A @ v, M @ v
    residual = float(
        np.linalg.norm(a - values[i] * b) / max(np.linalg.norm(a), np.linalg.norm(b), 1e-25)
    )
    if residual > 1e-5:
        raise ArithmeticError("Unresolved eigenvector.")
    return float(values[i]), v, residual


def _prediction(model, case, thermal, q0, start, pressure, actions, target):
    """Linearization in an equilibrated mechanical direction at fixed temperature."""
    e = model.engine

    def tangent(q, t):
        e.control(_blend(start, actions, t), _blend(pressure, target, t), thermal)
        return e.evaluate(q)

    f, K = tangent(q0, 0.0)
    direction = step(K, tangent(q0, 1.0)[0] - f)
    h = min(1.0, 1e-5 / max(np.max(abs(direction)), 1e-12))
    estimates = []
    for delta in (h, h * 0.5):
        change = (
            tangent(q0 + delta * direction, delta)[1] - tangent(q0 - delta * direction, -delta)[1]
        ) / (2 * delta)
        value, mode, error = spectrum(-change, K, "LA")
        if value <= 0:
            return dict(status="no_positive_factor"), None
        estimates.append(1 / value)
    if abs(estimates[1] - estimates[0]) > 1e-3 * estimates[1]:
        raise ArithmeticError("Linearized factor depends on derivative spacing.")
    return dict(status="linear_estimate", factor=estimates[-1], residual=error), mode


class Path:
    def __init__(self, model, name, prior):
        self.model = model
        self.case = model.study.cases[name]
        self.start = {} if prior is None else prior.actions
        self.pressure = {} if prior is None else prior.pressures
        self.before = None if prior is None else prior.temperature
        self.actions = dict(self.start) | self.case.actions
        self.target = dict(self.pressure) | self.case.pressures
        self.temperature = self.case.temperature or self.before

    def at(self, t):
        field = self.model.temperature(self.temperature, previous=self.before, fraction=t)
        self.model.engine.control(
            _blend(self.start, self.actions, t), _blend(self.pressure, self.target, t), field
        )
        return field

    def derivative(self, q, t, h=1e-5):
        """Differentiate the entire residual at fixed displacement within the step."""

        def residual(v):
            self.at(v)
            return self.model.engine.evaluate(q)[0]

        if not 0 <= t <= 1 or not 0 < h < 0.25:
            raise ValueError("Invalid derivative interval.")
        try:
            if t < h or t > 1 - h:
                d = h if t < h else -h
                return (-3 * residual(t) + 4 * residual(t + d) - residual(t + 2 * d)) / (2 * d)
            return (residual(t + h) - residual(t - h)) / (2 * h)
        finally:
            self.at(t)


def solve(model, name, restart):
    case = model.study.cases[name]
    if restart is None and case.parent:
        parent = solve(model, case.parent, None)
        if parent.checkpoint is None:
            return Result(
                None,
                dict(status="unresolved", reason="Parent failed.", parent=parent.report),
                None,
                None,
                None,
                None,
            )
        restart = parent.checkpoint
    if restart is not None and (
        restart.identity != model.identity
        or restart.name != case.parent
        or restart.geometry != case.geometry
    ):
        raise ValueError("Incompatible checkpoint, parent or geometry.")
    path = Path(model, name, restart)
    e = model.engine
    linear = case.geometry == "linear"
    q = np.zeros(e.coordinates.size) if restart is None else restart.q.copy()
    previous = 0.0
    history = [] if restart is None else list(restart.samples)
    events = [] if restart is None else list(restart.events)
    mode = None
    report = dict(
        status="computed",
        parent=case.parent,
        history=history,
        events=events,
        stability="static_samples" if case.stability else "unchecked",
        inherited_unchecked=any(sample["work_ratio"] is None for sample in history),
    )
    if case.buckling:
        if path.before != path.temperature:
            raise ValueError("Hold temperature fixed for a proportional buckling estimate.")
        if linear and case.parent:
            raise ValueError("Use nonlinear equilibrium for preload.")
        if restart and any(event["kind"] == "static" for event in events):
            raise ValueError("An earlier static event precludes a positive preload estimate.")
        report["prediction"], mode = _prediction(
            model, case, path.at(0.0), q, path.start, path.pressure, path.actions, path.target
        )
    if case.stability:
        if linear:
            raise ValueError("Use nonlinear geometry for static path checks.")
        e.control({}, {}, model.temperature(None))
        reference = e.evaluate(np.zeros_like(q), True)[1]
    schedule = [(i / case.steps, 0) for i in range(1, case.steps + 1)]
    while schedule:
        t, depth = schedule.pop(0)
        try:
            field = path.at(t)
            trial, K, error = e.equilibrium(q, linear)
            ratio = None
            if case.stability:
                ratio, mode, residual = spectrum(K, reference, "SA")
            strain = e.strains(linear)
            strength, util = e.section.recover(strain)
        except (ArithmeticError, ValueError) as exc:
            if isinstance(exc, ValueError):
                report.update(status="unresolved", reason=str(exc), interval=[previous, t])
                return Result(None, report, None, None, None, None)
            if depth < case.subdivisions:
                schedule[:0] = [((previous + t) / 2, depth + 1), (t, depth + 1)]
                continue
            report.update(status="unresolved", reason=str(exc), interval=[previous, t])
            return Result(None, report, None, None, None, None)
        governing = strength["governing"]
        crossings = []
        for kind, hit in (
            ("static", ratio is not None and ratio <= 1e-7),
            ("allowable", governing and governing["ratio"] >= 1),
        ):
            if hit and not any(v["kind"] == kind for v in events):
                crossings.append(
                    dict(
                        kind=kind,
                        case=name,
                        bracket=[previous, t],
                        location=governing if kind == "allowable" else None,
                        status="candidate"
                        if (
                            (kind == "static" and ratio is not None and ratio >= 0)
                            or (
                                kind == "allowable"
                                and governing
                                and governing["wall"] in strength["unverified_curvature"]
                            )
                        )
                        else "detected",
                    )
                )
        if crossings and depth < case.subdivisions:
            schedule[:0] = [((previous + t) / 2, depth + 1), (t, depth + 1)]
            continue
        events.extend(crossings)
        direction = (trial - q) / (t - previous)
        q = trial
        previous = t
        pressures = _blend(path.pressure, path.target, t)
        history.append(
            dict(
                case=name,
                geometry=case.geometry,
                temperature=path.temperature,
                fraction=t,
                error=error,
                work_ratio=ratio,
                eigen_residual=residual if case.stability else None,
                thermal=field.report(),
                strength=strength,
                actions=_blend(path.start, path.actions, t),
                pressures=pressures,
                signed_pressure={
                    p: sum(
                        pressures.get(cavity, 0.0) * faces.get(p, 0)
                        for cavity, faces in model.faces.items()
                    )
                    for p in model.profiles
                },
                mass=e.section.mass,
                post_event=any(v["kind"] == "static" for v in events),
            )
        )
    report.update(
        connections=e.connections(q),
        probes=e.probes(),
        reactions=e.reactions(),
        equilibrium="converged",
    )
    for field, value in (("peak", "stress"), ("governing", "ratio")):
        samples = [s for s in history if s["strength"][field] is not None]
        if samples:
            worst = max(samples, key=lambda s: s["strength"][field][value])
            report[field] = dict(
                case=worst["case"], fraction=worst["fraction"], **worst["strength"][field]
            )
    checkpoint = Checkpoint(
        model.identity,
        name,
        _frozen(q),
        MappingProxyType(path.actions),
        MappingProxyType(path.target),
        path.temperature,
        case.geometry,
        _frozen(direction),
        json.dumps(dict(history=history, events=events), allow_nan=False),
    )
    resultants = np.einsum("pij,pj->pi", e.section.abd, strain) - e.section.offset
    return Result(
        checkpoint,
        report,
        _frozen(e.raw.reshape(-1, 12)),
        _frozen(resultants),
        _frozen(util),
        None if mode is None else _frozen(mode),
    )
