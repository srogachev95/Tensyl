"""Numerical evidence at one resolution, shared by equilibrium and path searches."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, MutableMapping
from dataclasses import dataclass, field
from enum import StrEnum
from typing import Any


class Status(StrEnum):
    """Stable string values for analyses and study files. See the outcome table."""

    RESOLVED_ON_MESH = "resolved_on_mesh"
    ORDER_LIMIT = "order_limit"
    SOLVER_LIMIT = "solver_limit"
    SPECTRUM = "spectrum"
    POSITIVE = "positive"
    NONPOSITIVE = "nonpositive"
    UNRESOLVED_FOLLOWER = "unresolved_follower"
    UNRESOLVED = "unresolved"
    UNRESOLVED_MODE = "unresolved_mode"
    UNRESOLVED_SIGN = "unresolved_sign"
    UNRESOLVED_EQUILIBRIUM = "unresolved_equilibrium"
    UNRESOLVED_HARMONICS = "unresolved_harmonics"
    UNRESOLVED_OUTPUT = "unresolved_output"
    BRACKETED = "bracketed"
    NO_LOSS_SAMPLED = "no_loss_sampled"
    TESTED_BOUND = "tested_bound"
    INVALID_INVENTORY = "invalid_inventory"
    UNSTABLE_PRELOAD = "unstable_preload"
    INSTABILITY = "instability"
    STATIC_DIVERGENCE = "static_divergence"
    TURNING_POINT = "turning_point"
    LINEAR_ESTIMATE = "linear_estimate"
    NO_ESTIMATE = "no_estimate"
    PREDICTED = "predicted"
    NO_POSITIVE_MULTIPLIER = "no_positive_multiplier"
    STEP_LIMIT = "step_limit"
    TURN_LIMIT = "turn_limit"
    STEP_TOO_SMALL = "step_too_small"
    INCOMPLETE_PATH = "incomplete_path"
    BALANCED = "balanced"
    SOLVE_FAILED = "solve_failed"
    COMPUTED = "computed"
    INVALID = "invalid"
    ERROR = "error"
    UNCHECKED = "unchecked"
    RESOLVED = "resolved"
    MISSING = "missing"
    EQUILIBRIUM = "equilibrium"
    CHANGING = "changing"
    EDGE_TRANSITION = "edge_transition"
    PEAK_SWITCH = "peak_switch"
    PENDING = "pending"
    VERIFIED = "verified"
    FAILED = "failed"


@dataclass(slots=True, init=False)
class Evidence(MutableMapping[str, Any]):
    """One accepted sample or angular level, with the original table column names.

    An estimate may be absent even when a bound is available. Keep the
    governing orders and all diagnostic quantities with the tested basis.
    """

    orders: list[int]
    _metrics: dict[str, Any] = field(repr=False)

    def __init__(self, *, orders: Iterable[int], **metrics):
        self.orders = list(orders)
        self._metrics = {}
        self.update(metrics)

    @property
    def outcome(self) -> Status | None:
        return self._metrics.get("outcome")

    @property
    def estimate(self) -> float | None:
        return self._metrics.get("estimate")

    @property
    def bound(self) -> float | None:
        return self._metrics.get("bound")

    @property
    def drift(self) -> float | None:
        return self._metrics.get("drift")

    @property
    def residual(self) -> float | None:
        return self._metrics.get("residual")

    @property
    def bracket(self) -> tuple[float, float] | None:
        return self._metrics.get("bracket")

    def __getitem__(self, key: str) -> Any:
        return self.orders if key == "orders" else self._metrics[key]

    def __setitem__(self, key: str, value: Any) -> None:
        if key == "orders":
            self.orders = list(value)
        else:
            self._metrics[key] = Status(value) if key == "outcome" else value

    def __delitem__(self, key: str) -> None:
        del self._metrics[key]

    def __len__(self) -> int:
        return 1 + len(self._metrics)

    def __iter__(self) -> Iterator[str]:
        yield "orders"
        yield from self._metrics

    def to_dict(self) -> dict[str, Any]:
        """Plain columns for Polars and JSON, including nested equilibrium checks."""
        row = dict(self)
        if self.outcome is not None:
            row["outcome"] = self.outcome.value
        if "equilibria" in row:
            row["equilibria"] = [dict(entry) for entry in row["equilibria"]]
        return row
