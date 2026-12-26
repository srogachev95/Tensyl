"""Experimental independent angular and meridian checks for axial compression.

Keep the interval of first loss on each finite space. The Rayleigh vector
bounds the load from above and the successful shifted factors in every
family bound it from below. Re-solving the preload can move either bound.
"""

from copy import deepcopy
from dataclasses import asdict, dataclass, field
from math import gcd
from time import perf_counter

import numpy as np

from tensyl.shells.analysis.accuracy import Accuracy
from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.results.probe import readings
from tensyl.shells.system import families, reflection
from tensyl.shells.system.compact import Fit


@dataclass(frozen=True, slots=True)
class _Evidence:
    factor_interval: tuple[float, float]
    families: tuple


@dataclass(frozen=True, slots=True)
class _Trials:
    """Own one drawing, increment, space and set of probes for in-memory restarts."""

    base: object
    case: object
    fit: Fit
    probes: dict
    samples: dict = field(default_factory=dict)

    def sample(self, base, level, orders, limit):
        key = (level, orders)
        if key in self.samples:
            evidence, saved = self.samples[key]
            if saved["band_bytes"] > limit:
                raise MemoryError("The recorded trial exceeds the new band limit.")
            return evidence, dict(deepcopy(saved), reused=True, seconds=0.0)
        mode, row = _sample(base, self.case, orders, self.fit, self.probes, limit)
        row.update(reused=False, level=level, fit=asdict(self.fit))
        if mode.factor_interval is not None:
            evidence = _Evidence(mode.factor_interval, mode.families)
            self.samples[key] = evidence, deepcopy(row)
        return mode, row


@dataclass(frozen=True, slots=True)
class Comparison:
    """Keep unresolved quantities separate from a load on the last tested mesh."""

    history: tuple[dict, ...]
    next_mesh: tuple[int, int] | None
    reason: str
    _trials: _Trials = field(repr=False, compare=False)

    @property
    def factor(self):
        return self.history[-1]["factor"] if self.reason == "compared" else None

    def restart(
        self,
        *,
        accuracy,
        start,
        max_splits,
        max_solves,
        absolute=None,
        band_limit=families.DIRECT_LIMIT,
    ):
        """Retest all comparisons, counting saved trials against the total work limit."""
        trials = self._trials
        return check(
            trials.base,
            trials.case,
            accuracy=accuracy,
            fit=trials.fit,
            probes=trials.probes,
            start=start,
            max_splits=max_splits,
            max_solves=max_solves,
            absolute=absolute,
            band_limit=band_limit,
            _previous=trials,
        )


def replay(base, case, row, *, probes=None, band_limit=families.DIRECT_LIMIT):
    """Re-solve a saved level directly, without running any selection or stopping tests."""
    for _ in range(row["level"]):
        base = base.refine()
    if len(base._mesh.indices) != row["elements"]:
        raise ValueError("Use the original meridian mesh for replay.")
    settings = dict(row["fit"])
    settings["details"] = tuple(tuple(cell) for cell in settings["details"])
    orders = tuple(row["basis"]["orders"])
    mode, sample = _sample(base, case, orders, Fit(**settings), probes or {}, band_limit)
    if sample["basis"] != row["basis"] or sample["order"] != row["order"]:
        raise ValueError("The angular field differs from the recorded trial.")
    return mode, sample


def guard(candidate, mode, repeat, tolerance):
    """Require the whole enlarged interval to lie inside the requested window."""
    if not np.isfinite(candidate) or candidate <= 0 or not 0 < tolerance < 1:
        raise ValueError("Check the proposed multiplier and relative tolerance.")
    interval = mode.factor_interval
    lower, upper = candidate / (1 + tolerance), candidate / (1 - tolerance)
    phases = set(range(repeat // 2 + 1))
    complete = {f.phase for f in mode.families} == phases
    # Positive at L follows from the stronger shifts already factored:
    # K + L G = L (G - b K) + (1 + L b) K for each certified b.
    below = complete and all(1 + lower * f.bound > 0 for f in mode.families)
    above = interval is not None and interval[1] <= upper
    return dict(
        window=(lower, upper),
        interval=interval,
        complete=complete,
        lower_pass=below,
        upper_pass=above,
        passed=bool(interval and below and above),
    )


def _sample(base, case, orders, fit, probes, limit):
    start = perf_counter()
    model = base.fourier(orders, enrichment=fit)
    repeat = model.repeats
    perturbations = tuple(range(orders[-1] + 1))
    paired = reflection.axis(model, case) is not None
    cost = families.direct_bytes(model, families.split(perturbations, repeat), paired=paired)
    if cost > min(limit, families.DIRECT_LIMIT):
        raise MemoryError(f"Direct stability bands require an estimated {cost} bytes.")
    state = model.solve(case, geometry="linear")
    mode = state.linear_buckling(orders=perturbations)
    values, locations = readings(probes, state)
    row = dict(
        elements=len(base._mesh.indices),
        order=orders[-1],
        basis=model.space.record(),
        factor=mode.factor,
        interval=mode.factor_interval,
        residual=mode.residual,
        balance=mode.equilibrium_residual,
        status=str(mode.status),
        families=[asdict(f) for f in mode.families],
        band_bytes=cost,
        values=values,
        peaks={k: asdict(v) for k, v in locations.items()},
        seconds=perf_counter() - start,
    )
    return mode, row


def _compare(old, new, mode, repeat, control, absolute):
    result = guard(old["factor"], mode, repeat, control.stability)
    outputs = {}
    for k, v in new["values"].items():
        prior = old["values"][k]
        delta = abs(prior - v)
        outputs[k] = dict(
            change=delta,
            passed=bool(delta <= absolute.get(k, 0) + control.output * max(abs(v), abs(prior))),
        )
    result["outputs"] = outputs
    result["passed"] &= all(item["passed"] for item in outputs.values())
    return result


def _windows(base, start, step, end, splits):
    # At each mesh repeat the last two angular comparisons. Meridian
    # differences must compare the same angular space on both meshes.
    orders = list(range(start, end, step)) + [end]
    for level in range(splits + 1):
        for n in orders if level == 0 else orders[-3:]:
            yield base, level, n
        if level < splits:
            base = base.refine()


def check(
    base,
    case,
    *,
    accuracy: Accuracy,
    fit: Fit,
    start,
    max_splits,
    max_solves,
    probes=None,
    absolute=None,
    band_limit=families.DIRECT_LIMIT,
    _previous=None,
):
    """Compare fully rebalanced pencils, keeping the last two changes on each axis.

    The caller sets the first harmonic cutoff. The guard width in Accuracy
    sets the number of additional periodic orders in each angular step.
    Only a complete direct search supplies evidence for a comparison.
    """
    repeat = gcd(*(b.count for b in base.assembly.region_map.values()))
    if (
        base.coupled
        or base.is_graph
        or not repeat
        or not case.axial_force < 0
        or case.pressure
        or case.pressure_gradient
        or case.stage_inputs
        or case.loads
        or case.delta_temperature
    ):
        raise ValueError("Use a prepared landed shell and a compressive axial increment.")
    if not isinstance(fit, Fit) or accuracy.enrichment == "off":
        raise ValueError("The compact comparison needs an active Fit.")
    for value in (start, max_splits, max_solves, band_limit):
        if type(value) is not int or value < 0:
            raise ValueError("Use nonnegative integer work limits.")
    end = repeat * min(accuracy.max_pairs, accuracy.max_order // repeat)
    if not repeat * accuracy.min_pairs <= start <= end or start % repeat:
        raise ValueError("Choose a periodic starting order within the accuracy limits.")
    probes, absolute = probes or {}, absolute or {}
    if set(absolute) - probes.keys() or any(not 0 <= x < np.inf for x in absolute.values()):
        raise ValueError("Use finite nonnegative absolute tolerances for named probes.")
    windows = _windows(base, start, repeat * accuracy.guard, end, max_splits)
    trials = _Trials(base, case, fit, dict(probes))
    if _previous is not None:
        if (
            _previous.base is not base
            or _previous.case is not case
            or (_previous.fit != fit or _previous.probes != probes)
        ):
            raise ValueError("Restart the original drawing, case, fit and probes.")
        trials.samples.update(_previous.samples)
    return _compare_meshes(windows, repeat, end, trials, accuracy, absolute, max_solves, band_limit)


def _compare_meshes(windows, repeat, end, trials, control, absolute, max_solves, band_limit):
    history = []
    last = {}
    for base, level, n in windows:
        mesh = len(base._mesh.indices), n
        if len(history) >= max_solves:
            return Comparison(tuple(history), mesh, "solve_limit", trials)
        try:
            mode, row = trials.sample(base, level, tuple(range(0, n + 1, repeat)), band_limit)
        except (MemoryError, ArithmeticError, np.linalg.LinAlgError, ConvergenceError) as exc:
            return Comparison(tuple(history), mesh, str(exc), trials)
        history.append(row)
        if mode.factor_interval is None:
            return Comparison(tuple(history), mesh, "missing_bound", trials)
        for name, key in (("angular", ("s", level)), ("meridian", ("n", n))):
            if key in last:
                row[name] = _compare(last[key], row, mode, repeat, control, absolute)
            last[key] = row
        if n == end and _settled(history, end):
            return Comparison(tuple(history), None, "compared", trials)
    next_mesh = history[-1]["elements"] * 2, history[-1]["order"]
    return Comparison(tuple(history), next_mesh, "refinement_limit", trials)


def _settled(history, end):
    rows = [r for r in history if r["order"] == end]
    if len(rows) < 3:
        return False
    for row in rows[-2:]:
        if not row.get("meridian", {}).get("passed"):
            return False
        angular = [r for r in history if r["elements"] == row["elements"]]
        if len(angular) < 3 or not all(r["angular"]["passed"] for r in angular[-2:]):
            return False
    return True
