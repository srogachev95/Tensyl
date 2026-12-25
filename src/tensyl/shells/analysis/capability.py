"""Hardware tests with a fixed preload and one variable applied action."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from math import fsum
from typing import Any

import numpy as np

from tensyl.shells.drawing.loads import Case
from tensyl.shells.drawing.topology import Action
from tensyl.shells.results.evidence import Evidence, Status
from tensyl.shells.results.sizing import ALLOWANCE


@dataclass(frozen=True, kw_only=True)
class DeltaPressure:
    """Signed, uniform addition to the differential on the selected shell faces."""

    target: str | tuple[str, ...]
    through: float
    reaction: str | tuple[str, ...] | None = None
    balance_at: str | None = None
    ends: Mapping[str, str] = field(default_factory=dict)

    @property
    def parts(self):
        return (self.target,) if isinstance(self.target, str) else tuple(self.target)

    def __post_init__(self):
        if not self.parts or len(set(self.parts)) != len(self.parts):
            raise ValueError("Select at least one distinct pressure face.")
        if not np.isfinite(self.through) or not self.through:
            raise ValueError("Choose a finite nonzero signed differential.")


@dataclass(frozen=True)
class Point:
    """Signed test input, independent of preload. Factor one reaches the requested bound."""

    factor: float
    load: float
    state: Any
    losses: tuple[int, ...]


@dataclass
class Capability:
    """First sampled instability or a bound. Predictions have no critical load."""

    test: Any
    method: str
    orders: tuple
    status: Status = Status.UNRESOLVED
    diagnostic: str = ""
    last_stable: Point | None = None
    event: Point | None = None
    prediction: float | None = None
    modes: tuple = ()
    history: list[Evidence] = field(default_factory=list)
    rejected: list = field(default_factory=list)
    turns: list = field(default_factory=list)
    later: list = field(default_factory=list)
    findings: list = field(default_factory=list)
    fixture: dict = field(default_factory=dict)
    convergence: Any = None
    required: float | None = None

    @property
    def requirement(self):
        """Verdict on the supplied increment. A prediction is never a verified test."""
        if self.required is None:
            return None
        if self.method != "nonlinear" or not self.convergence:
            return "unresolved"
        row = self.convergence.history[-1]
        return verdict(self.required, row.get("bound"), self.bracket, self.convergence.history)

    @property
    def critical(self):
        return self.event.load if self.event is not None and self.status != "unresolved" else None

    @property
    def bracket(self):
        if self.event is not None and self.last_stable is not None:
            return self.last_stable.load, self.event.load
        return None

    @property
    def bound(self):
        if self.status == "tested_bound" and self.last_stable is not None:
            return self.last_stable.load
        return None

    def table(self):
        import polars as pl

        return pl.DataFrame([r.to_dict() for r in self.history])


def interval(bracket):
    """Magnitudes in order of increasing progress, including negative dP."""
    return tuple(sorted(map(abs, bracket)))


def bracket_change(history):
    """Largest motion of either endpoint across the two final searches."""
    if len(history) < 2 or any(not r.get("bracket") for r in history[-2:]):
        return None
    a, b = (interval(r["bracket"]) for r in history[-2:])
    return max(abs(a[0] - b[0]), abs(a[1] - b[1]))


def verdict(target, bound, bracket, history):
    """Compare signed test progress without crossing the requested cap.

    A sampled bound needs its own evidence. A measured event uses the near
    edge of the final bracket and the observed motion of both endpoints.
    """
    if len(history) < 2 or not np.isfinite(target) or target == 0:
        return "unresolved"
    if history[-1].get("quality") != "settled":
        return "unresolved"
    if bound is not None:
        if (
            all(
                r.get("bound") is not None and r["bound"] / target >= 1 - 1e-13
                for r in history[-2:]
            )
            and bound / target >= 1 - 1e-13
        ):
            return "pass"
        return "unresolved"
    delta = bracket_change(history)
    if not bracket or delta is None:
        return "unresolved"
    if any(x * target < 0 for r in history[-2:] for x in r["bracket"]):
        return "unresolved"
    coarse = interval(history[-2]["bracket"])
    lo, hi = interval(bracket)
    margin = ALLOWANCE * delta
    if coarse[1] < abs(target) and hi + margin < abs(target):
        return "fail"
    if coarse[0] > abs(target) and lo - margin > abs(target):
        return "pass"
    return "unresolved"


def progress(required, limit):
    if not np.isfinite(limit) or not limit:
        raise ValueError("Choose a finite nonzero search limit.")
    if required is None:
        return 1.0
    if isinstance(required, bool) or not np.isfinite(required) or not 0 < required / limit <= 1:
        raise ValueError(
            "Specify a nonzero requirement in the test direction within the search limit."
        )
    return required / limit


def test_limit(test):
    """A single component has its signed physical units. A combination uses a factor."""
    if isinstance(test, DeltaPressure):
        return test.through
    if isinstance(test, Action):
        components = [
            v for v in (test.axial, test.radial, test.circumferential, test.rotation) if v
        ]
        if not components:
            raise ValueError("Use a nonzero Action.")
        return float(components[0]) if len(components) == 1 else 1.0
    raise TypeError("Choose DeltaPressure or Action.")


def search_reading(report):
    """Export the best available estimate without promoting a bound to a load."""
    if not report:
        return {}
    row = report.history[-1]
    return dict(
        test_quality=row["quality"],
        test_reason=row["reason"],
        test_action=row["action"],
        test_modes=row.get("governing_orders", [row["mode_order"]] if "mode_order" in row else []),
        tested_bound=row.get("bound"),
        test_estimate=row.get("estimate"),
        equilibrium_orders=row.get("equilibrium_orders"),
    )


def path_evidence(report):
    """Compact proof for sweep rows. Preserve both brackets and all rejected steps."""
    if not report:
        return []
    return [
        dict(
            orders=h["orders"],
            outcome=h["outcome"],
            estimate=h["estimate"],
            drift=h["drift"],
            quality=h.get("quality", "unavailable"),
            reason=h.get("reason", "unchecked"),
            equilibrium_orders=h.get("equilibrium_orders", [0]),
            bracket=h["bracket"],
            bound=h["bound"],
            rejected=h["rejected"],
            samples=h["sample_count"],
            mode_residual=h.get("mode_residual"),
            max_motion=max((row["motion"] for row in h.get("equilibria", ())), default=None),
            max_work=max((row["work"] for row in h.get("equilibria", ())), default=None),
        )
        for h in report.history
    ]


class Path:
    """Map a scalar factor to a physical problem. No mutation of service case data."""

    def __init__(self, model, test, preload, loads):
        self.model = model
        self.test = test
        if model.restraint is not None:
            preload = preload or model.restraint.case
            if preload != model.restraint.case or loads:
                raise ValueError("Incompatible preload. Use the extracted reference.")
        self.preload = preload or Case(name="unloaded")
        self.loads = tuple(loads)
        self.fixture = {}
        if isinstance(test, DeltaPressure):
            from tensyl.shells.system._junction import support_directions
            from tensyl.shells.system._pressure import cuts

            graph = model.layout
            if not set(test.parts) <= model.assembly.parts.keys():
                raise ValueError("Unknown pressure target.")
            required = cuts(model, set(test.parts))
            if set(test.ends) != required:
                raise ValueError(f"Specify ends at exactly the exposed cuts {sorted(required)}.")
            for name, choice in test.ends.items():
                if self.preload.ends.get(name, choice) != choice:
                    raise ValueError(f"Cannot change preload closure at {name}.")
            self.scale = test.through
            self.preload = replace(self.preload, ends={**self.preload.ends, **test.ends})
            areas = {}
            for part in test.parts:
                area = 0.0
                for side, sign in (("start", 1), ("end", -1)):
                    end = part + "." + side
                    radius = graph.points[end][1]
                    if test.ends.get(graph.ends.get(end)) != "closed":
                        area += sign * np.pi * radius**2
                areas[part] = float(area)
            net = fsum(areas.values())
            if abs(net) <= 16 * np.finfo(float).eps * fsum(map(abs, areas.values())):
                net = 0.0
            paths = (
                (test.reaction,) if isinstance(test.reaction, str) else tuple(test.reaction or ())
            )
            if test.balance_at is not None:
                ring = graph.rings.get(test.balance_at)
                if (
                    paths
                    or ring is None
                    or not any(e.split(".")[0] in test.parts for e in ring.ends)
                ):
                    raise ValueError(
                        "Choose a balancing rim on the selection or name reaction supports."
                    )
            elif not paths and net:
                raise ValueError("Specify the axial reaction path for pressure thrust.")
            supports = set()
            for name, edge in model.supports.items():
                if support_directions(edge)[0]:
                    supports.add(name)
            if model.restraint is not None:
                supports.update(model.restraint.cuts)
            if paths and set(paths) != supports:
                raise ValueError(f"Name the axial reaction supports {sorted(supports)}.")
            self.fixture = dict(
                areas=areas,
                thrust=net * self.scale,
                reaction=paths,
                balance_at=test.balance_at,
                cap_areas={
                    k: np.pi * graph.rings[k].radius ** 2
                    for k, v in test.ends.items()
                    if v == "closed"
                },
                ends=dict(test.ends),
                planar=model.boundary.check(self.at(0.0)[0]),
            )
        elif isinstance(test, Action):
            amp = np.array([test.axial, test.radial, test.circumferential, test.rotation])
            if not np.any(amp):
                raise ValueError("Use a nonzero Action.")
            f = model._actions([test])
            T, _ = model.coordinates.restriction(
                model.space.constraints, model.boundary.check(self.preload)
            )
            if not np.any(T.T @ f.ravel()):
                raise ValueError("Applied action is completely restrained.")
            self.scale = test_limit(test)
            self.fixture = dict(
                at=test.at,
                radius=model.layout.rings[test.at].radius,
                order=test.order,
                measure=test.measure,
                pattern=test.pattern,
                phase=test.phase,
                amplitudes=amp.tolist(),
                ends=dict(self.preload.ends),
            )
        else:
            raise TypeError("Test a DeltaPressure or an Action.")
        self.fixture["supports"] = tuple(model.supports)

    def at(self, factor):
        a = self.test
        if isinstance(a, DeltaPressure):
            inc = dict(self.preload.increments)
            for p in a.parts:
                inc[p] = inc.get(p, 0.0) + factor * a.through
            balance = None if a.balance_at is None else (a.balance_at, a.parts, factor * a.through)
            return replace(self.preload, increments=inc, _balance=balance), self.loads
        var = replace(
            a,
            **{
                k: factor * getattr(a, k)
                for k in ("axial", "radial", "circumferential", "rotation")
            },
        )
        return self.preload, (*self.loads, var)

    def solve(self, factor, initial=None):
        case, loads = self.at(factor)
        return self.model.solve(case, loads=loads, initial=initial)
