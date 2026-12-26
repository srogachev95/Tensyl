"""Check local polynomials separately from harmonic and meridian resolution.

An experimental comparison for continuous strips in linear compression.
A wider solve below challenges the chosen field on the same meridian at
the same Fourier cutoff. A change to the proposed degrees invalidates
the previous angular and lengthwise decisions.
"""

from dataclasses import asdict, dataclass, field, replace

import numpy as np

from tensyl.shells.analysis.accuracy import Accuracy
from tensyl.shells.analysis.linear_check import _compare, _refined, _Trials, check
from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.system import families
from tensyl.shells.system.compact import Fit


@dataclass(frozen=True, slots=True)
class Selection:
    """A proposed field is usable only after every independent comparison."""

    history: tuple[dict, ...]
    accepted: dict | None
    reason: str
    next_trial: dict | None
    _initial: _Trials = field(repr=False, compare=False)
    _records: dict = field(repr=False, compare=False)

    @property
    def factor(self):
        return None if self.accepted is None else self.accepted["factor"]

    def restart(
        self,
        *,
        accuracy,
        start,
        max_degree,
        max_splits,
        max_solves,
        absolute=None,
        band_limit=families.DIRECT_LIMIT,
    ):
        """Retest every decision, including earlier stops, with new limits."""
        return _select(
            self._initial,
            accuracy,
            start,
            max_degree,
            max_splits,
            max_solves,
            absolute or {},
            band_limit,
            {fit: replace(t, samples=t.samples.copy()) for fit, t in self._records.items()},
        )


def _challenges(fit):
    for axis in ("stock", "panel"):
        for step in (1, 2):
            yield axis, replace(fit, **{axis: getattr(fit, axis) + step})
    yield "both", replace(fit, stock=fit.stock + 2, panel=fit.panel + 2)
    # Vary both limits. Changing just the inactive one duplicates the trial.
    for name, ratio in (("shorter", 0.75), ("longer", 1.25)):
        yield name, replace(fit, reach=ratio * fit.reach, cap=ratio * fit.cap)


@dataclass(slots=True)
class _Search:
    initial: _Trials
    accuracy: Accuracy
    max_degree: int
    max_solves: int
    absolute: dict
    band_limit: int
    records: dict
    history: list = field(default_factory=list)

    def finish(self, reason, *, accepted=None, next_trial=None):
        return Selection(
            tuple(self.history), accepted, reason, next_trial, self.initial, self.records
        )

    def challenge(self, candidate, fit):
        level = candidate["level"]
        base = _refined(self.initial.base, level)
        orders = tuple(candidate["basis"]["orders"])
        repeat = orders[1]
        reference, _ = self.records[fit].samples[level, orders]
        previous = {}
        failed = set()
        for axis, wider in _challenges(fit):
            trial = dict(
                axis=axis, elements=candidate["elements"], order=orders[-1], fit=asdict(wider)
            )
            if max(wider.panel, wider.stock) > self.max_degree:
                return self.finish("degree_limit", next_trial=trial)
            if len(self.history) >= self.max_solves:
                return self.finish("solve_limit", next_trial=trial)
            if wider not in self.records:
                self.records[wider] = replace(self.initial, fit=wider, samples={})
            try:
                mode, row = self.records[wider].sample(base, level, orders, self.band_limit)
            except (MemoryError, ArithmeticError, np.linalg.LinAlgError, ConvergenceError) as exc:
                return self.finish(str(exc), next_trial=trial)
            row.update(axis=axis)
            self.history.append(row)
            if mode.factor_interval is None:
                return self.finish("missing_bound", next_trial=trial)
            row["candidate"] = _compare(
                candidate, row, mode, repeat, self.accuracy, self.absolute, reference
            )
            if not row["candidate"]["passed"]:
                failed.add(axis)
            if axis in previous:
                prior, evidence = previous[axis]
                row["previous"] = _compare(
                    prior, row, mode, repeat, self.accuracy, self.absolute, evidence
                )
                if not row["previous"]["passed"]:
                    failed.add(axis)
            previous[axis] = row, mode
        if not failed:
            return self.finish("compared", accepted=candidate)
        return replace(
            fit,
            stock=fit.stock + (2 if failed & {"stock", "both"} else 0),
            panel=fit.panel + (2 if failed - {"stock"} else 0),
        )


def _select(initial, accuracy, start, max_degree, max_splits, max_solves, absolute, limit, records):
    fit = initial.fit
    if not isinstance(fit, Fit) or not fit.sharp or fit.details or accuracy.enrichment != "auto":
        raise ValueError(
            "Use automatic selection with a sharp polynomial fit without detail cells."
        )
    if not 0 < fit.reach < 0.4 or not 0 < 1.25 * fit.cap < np.pi:
        raise ValueError("Allow independent shorter and longer panel supports.")
    if type(max_degree) is not int or max_degree < max(3, fit.stock, fit.panel):
        raise ValueError("Allow at least the starting polynomial degrees.")
    if type(max_solves) is not int or max_solves < 0:
        raise ValueError("Use a nonnegative integer solve limit.")
    search = _Search(initial, accuracy, max_degree, max_solves, absolute, limit, records)
    while True:
        result = check(
            initial.base,
            initial.case,
            accuracy=accuracy,
            start=start,
            max_splits=max_splits,
            max_solves=max_solves - len(search.history),
            auto_order=True,
            fit=fit,
            probes=initial.probes,
            section=initial.section,
            absolute=absolute,
            band_limit=limit,
            _previous=records.get(fit),
        )
        records[fit] = result._trials
        for row in result.history:
            row["axis"] = "mesh"
            search.history.append(row)
        if result.reason == "angular_limit":
            # The omitted motion may be local. Give a cheaper start one
            # retry at the established degrees within the same limits.
            reference = replace(fit, stock=max(fit.stock, 6), panel=max(fit.panel, 7))
            if reference != fit and max(reference.stock, reference.panel) + 2 <= max_degree:
                search.history[-1]["retry"] = dict(reason=result.reason, fit=asdict(reference))
                fit = reference
                continue
        if result.accepted is None:
            elements, order = result.next_mesh
            return search.finish(
                result.reason,
                next_trial=dict(axis="mesh", elements=elements, order=order, fit=asdict(fit)),
            )
        choice = search.challenge(result.accepted, fit)
        if isinstance(choice, Selection):
            return choice
        fit = choice


def select(
    base,
    case,
    *,
    fit: Fit,
    accuracy: Accuracy,
    start,
    max_degree,
    max_splits,
    max_solves,
    section=None,
    probes=None,
    absolute=None,
    band_limit=families.DIRECT_LIMIT,
):
    """Test land, panel, joint degree growth and two changes in support length.

    Degrees advance by two on the failing supports. Recheck both meshes
    and Fourier orders at every proposed degree. At the harmonic limit,
    retry a lower start at degrees of at least 6/7 if two additional
    degree checks fit the degree limit. Saved trials count toward
    the solve budget, even on restart. The result covers the requested
    load and readings only. A mode group needs a separate comparison.
    """
    initial = _Trials(base, case, fit, dict(probes or {}), section, True)
    return _select(
        initial, accuracy, start, max_degree, max_splits, max_solves, absolute or {}, band_limit, {}
    )
