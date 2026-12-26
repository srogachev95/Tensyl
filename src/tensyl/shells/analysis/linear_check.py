"""Experimental independent angular and meridian checks for axial compression.

Keep the interval of first loss on each finite space. The Rayleigh vector
bounds the load from above and the successful shifted factors in every
family bound it from below. Re-solving the preload can move either bound.
"""

from copy import deepcopy
from dataclasses import asdict, dataclass, field, replace
from itertools import pairwise
from math import gcd
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np

from tensyl.shells.analysis.accuracy import Accuracy
from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.results.probe import Probe, readings
from tensyl.shells.results.sizing import compare
from tensyl.shells.system import families, reflection
from tensyl.shells.system.compact import Fit

if TYPE_CHECKING:
    from tensyl.shells.solution import Solution


@dataclass(frozen=True, slots=True)
class _PeakField:
    """Replay nodal motion without retaining factors or a hierarchy of meshes."""

    base: object
    level: int
    orders: tuple
    fit: Fit
    motion: "Solution"

    def recover(self):
        model = _refined(self.base, self.level).fourier(self.orders, enrichment=self.fit)
        return replace(self.motion, model=model)


@dataclass(frozen=True, slots=True)
class _Evidence:
    factor_interval: tuple[float, float] | None
    families: tuple
    field: _PeakField | None


@dataclass(frozen=True, slots=True)
class _Trials:
    """Own one drawing, increment, space and set of probes for in-memory restarts."""

    base: object
    case: object
    fit: Fit
    probes: dict
    section: tuple[str, float] | None
    auto_order: bool
    samples: dict = field(default_factory=dict)

    def sample(self, base, level, orders, limit):
        key = (level, orders)
        if key in self.samples:
            evidence, saved = self.samples[key]
            if saved["band_bytes"] > limit:
                raise MemoryError("The recorded trial exceeds the new band limit.")
            return evidence, dict(deepcopy(saved), reused=True, seconds=0.0)
        mode, row, state = _sample(
            base, self.case, orders, self.fit, self.probes, limit, self.section
        )
        row.update(reused=False, level=level, fit=asdict(self.fit))
        motion = None
        if row["peaks"]:
            saved = replace(state, model=None, _tangent=None, _reactions=None)
            motion = _PeakField(self.base, level, orders, self.fit, saved)
        evidence = _Evidence(mode.factor_interval, mode.families, motion)
        if mode.factor_interval is not None:
            self.samples[key] = evidence, deepcopy(row)
        return evidence, row


@dataclass(frozen=True, slots=True)
class Comparison:
    """Keep unresolved quantities separate from a load on the last tested mesh."""

    history: tuple[dict, ...]
    next_mesh: tuple[int, int] | None
    reason: str
    _trials: _Trials = field(repr=False, compare=False)

    @property
    def accepted(self):
        """The last solve may be a lower-order comparison on an earlier mesh."""
        if self.reason != "compared":
            return None
        return max(self.history, key=lambda r: (r["level"], r["order"]))

    @property
    def factor(self):
        row = self.accepted
        return row["factor"] if row is not None else None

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
            section=trials.section,
            auto_order=trials.auto_order,
            start=start,
            max_splits=max_splits,
            max_solves=max_solves,
            absolute=absolute,
            band_limit=band_limit,
            _previous=trials,
        )


def _refined(base, level):
    for _ in range(level):
        base = base.refine()
    return base


def replay(base, case, row, *, probes=None, band_limit=families.DIRECT_LIMIT):
    """Re-solve a saved level directly, without running any selection or stopping tests."""
    base = _refined(base, row["level"])
    if len(base._mesh.indices) != row["elements"]:
        raise ValueError("Use the original meridian mesh for replay.")
    settings = dict(row["fit"])
    settings["details"] = tuple(tuple(cell) for cell in settings["details"])
    orders = tuple(row["basis"]["orders"])
    section = row.get("section")
    station = (section["part"], section["u"]) if section else None
    mode, sample, _ = _sample(
        base, case, orders, Fit(**settings), probes or {}, band_limit, station
    )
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


def _section(state, station):
    """Check the signed line integral and start cut under pure cylinder compression."""
    part, u = station
    line = state.pickup(part, u=u).row(0, named=True)
    total = line["land_force"] + line["acreage_force"]
    applied = state.case.axial_force
    support = float(state.reactions[0, 0, 0])
    start = support - applied
    pickup = line["pickup"]
    if pickup is None or not np.isfinite([total, start, support, pickup]).all():
        raise ArithmeticError("Unresolved section force or pickup.")
    return dict(
        part=part,
        u=u,
        applied=applied,
        start=start,
        support=support,
        total=total,
        pickup=pickup,
        force_error=max(abs(total - applied), abs(start + applied), abs(support)) / abs(applied),
    )


def _sample(base, case, orders, fit, probes, limit, section):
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
    report = _section(state, section) if section is not None else None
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
    )
    if report is not None:
        row["section"] = report
    if locations:
        row["refined_peaks"] = {}
        for name in locations:
            value, where = probes[name].refined(state)
            row["refined_peaks"][name] = dict(value=value, site=asdict(where))
    row["seconds"] = perf_counter() - start
    return mode, row, state


def _peak_changes(old, new, prior, current, control, absolute):
    """Compare signed readings on both grids at all four governing sites."""
    if not new["peaks"]:
        return {}
    before, after = prior.field.recover(), current.field.recover()
    outputs = {}
    for name in new["peaks"]:
        sites = []
        sampling = 0.0
        for row in (old, new):
            dense = row["refined_peaks"][name]
            sites.extend((Probe(**row["peaks"][name]), Probe(**dense["site"])))
            sampling = max(sampling, abs(row["values"][name] - dense["value"]))
        stations = []
        cross = 0.0
        for site in dict.fromkeys(sites):
            a, b = site(before), site(after)
            stations.append(dict(site=asdict(site), before=a, after=b))
            change = abs(b - a)
            cross = max(cross, change) if np.isfinite(change) else np.inf
        item = compare(
            new["values"][name],
            old["values"][name],
            control.output,
            absolute.get(name, 0),
            "settled",
            sampling=sampling,
            switched=len({(site.member, site.fiber) for site in sites}) > 1,
            cross_change=cross,
        )
        outputs[name] = dict(**item, stations=stations, passed=item["status"] == "resolved")
    return outputs


def _compare(old, new, mode, repeat, control, absolute, previous):
    result = guard(old["factor"], mode, repeat, control.stability)
    outputs = _peak_changes(old, new, previous, mode, control, absolute)
    for k, v in new["values"].items():
        if k in outputs:
            continue
        prior = old["values"][k]
        delta = abs(prior - v)
        outputs[k] = dict(
            change=delta,
            passed=bool(delta <= absolute.get(k, 0) + control.output * max(abs(v), abs(prior))),
        )
    if "section" in new:
        a, b = old["section"], new["section"]
        change = abs(a["pickup"] - b["pickup"])
        pickup_ok = change <= control.output * max(abs(a["pickup"]), abs(b["pickup"]))
        result["section"] = dict(
            pickup_change=change,
            pickup_pass=pickup_ok,
            force_pass=b["force_error"] <= control.force,
        )
        result["passed"] &= pickup_ok and result["section"]["force_pass"]
    result["outputs"] = outputs
    result["passed"] &= all(item["passed"] for item in outputs.values())
    return result


def _length_settled(history, end):
    finest = [r for r in history if r["order"] == end]
    return len(finest) >= 3 and all(r["meridian"]["passed"] for r in finest[-2:])


def _windows(base, start, step, limit, splits, auto_order, history):
    orders = [*range(start, limit, step), limit]
    active = orders[:3] if auto_order else orders
    recent = []
    done = set()
    for level in range(splits + 1):
        recent = [*recent[-2:], (base, level)]
        if auto_order:
            # Test the length first at the proposed final order. Only the
            # last two meridians can enter the angular acceptance test.
            yield base, level, active[-1], active
            done.add((level, active[-1]))
            while _length_settled(history, active[-1]):
                for prior, index in recent[-2:]:
                    for n in active[-3:-1]:
                        if (index, n) not in done:
                            yield prior, index, n, active
                            done.add((index, n))
                if active[-1] == limit:
                    break
                # The angular test failed. Keep the three meshes fixed,
                # then check both length changes again at the new order.
                active = orders[: len(active) + 1]
                for prior, index in recent:
                    yield prior, index, active[-1], active
                    done.add((index, active[-1]))
        else:
            for n in active if level == 0 else active[-3:]:
                yield base, level, n, active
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
    section=None,
    auto_order=False,
    absolute=None,
    band_limit=families.DIRECT_LIMIT,
    _previous=None,
):
    """Compare fully rebalanced pencils, keeping the last two changes on each axis.

    The caller sets the first harmonic cutoff. The guard width in Accuracy
    sets the number of additional periodic orders in each angular step.
    Only a complete direct search supplies evidence for a comparison.
    On a sharp cylinder section=(part, u) also requires the section
    integral and start reaction to close within accuracy.force of the
    applied load, and pickup to settle within accuracy.output.
    With auto_order test two meridian changes at the third cutoff
    before solving the two lower orders on the last two meshes. If
    their angular checks fail, raise the cutoff on the same three
    meshes within accuracy.max_order and accuracy.max_pairs.
    For peaks, bisect the reporting grid on both solutions. Compare
    both signed fields at every winning station and fiber. A switch
    of member or fiber leaves the comparison unresolved.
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
    if section is not None:
        part, u = section
        if not fit.sharp or part not in base.assembly.parts or not 0 <= u <= 1:
            raise ValueError("Choose a station on a sharp cylinder for axial force balance.")
        section = (part, float(u))
    for value in (start, max_splits, max_solves, band_limit):
        if type(value) is not int or value < 0:
            raise ValueError("Use nonnegative integer work limits.")
    end = repeat * min(accuracy.max_pairs, accuracy.max_order // repeat)
    if not repeat * accuracy.min_pairs <= start <= end or start % repeat:
        raise ValueError("Choose a periodic starting order within the accuracy limits.")
    probes, absolute = probes or {}, absolute or {}
    if set(absolute) - probes.keys() or any(not 0 <= x < np.inf for x in absolute.values()):
        raise ValueError("Use finite nonnegative absolute tolerances for named probes.")
    step = repeat * accuracy.guard
    if auto_order and start + 2 * step > end:
        raise ValueError("Automatic order selection needs room for two angular comparisons.")
    trials = _Trials(base, case, fit, dict(probes), section, auto_order)
    if _previous is not None:
        if (
            _previous.base is not base
            or _previous.case is not case
            or _previous.fit != fit
            or _previous.probes != probes
            or _previous.section != section
        ):
            raise ValueError("Restart the original drawing, case, fit and probes.")
        trials.samples.update(_previous.samples)
    history = []
    windows = _windows(base, start, step, end, max_splits, auto_order, history)
    return _compare_meshes(
        windows, history, repeat, trials, accuracy, absolute, max_solves, band_limit
    )


def _compare_meshes(windows, history, repeat, trials, control, absolute, max_solves, band_limit):
    tested = {}
    for base, level, n, orders in windows:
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
        # The wider solve may have run first.
        tested[level, n] = row, mode
        if (level - 1, n) in tested:
            prior, previous = tested[level - 1, n]
            row["meridian"] = _compare(prior, row, mode, repeat, control, absolute, previous)
        for lo, hi in pairwise(orders):
            if n in (lo, hi) and (level, lo) in tested and (level, hi) in tested:
                prior, previous = tested[level, lo]
                wider, evidence = tested[level, hi]
                wider["angular"] = _compare(
                    prior, wider, evidence, repeat, control, absolute, previous
                )
        end = orders[-1]
        if not _length_settled(history, end):
            continue
        recent = [r for r in history if r["order"] == end][-3:]
        comparisons = [
            tested[r["level"], order][0]["angular"]
            for r in recent[-2:]
            for order in orders[-2:]
            if (r["level"], order) in tested and "angular" in tested[r["level"], order][0]
        ]
        if len(orders) < 3 or len(comparisons) != 4:
            continue
        if all(c["passed"] for c in comparisons):
            return Comparison(tuple(history), None, "compared", trials)
        limit = repeat * min(control.max_pairs, control.max_order // repeat)
        if trials.auto_order and end == limit:
            next_mesh = recent[0]["elements"], end + repeat * control.guard
            return Comparison(tuple(history), next_mesh, "angular_limit", trials)
    latest = max(history, key=lambda r: (r["level"], r["order"]))
    next_order = latest["order"] if trials.auto_order else orders[-3:][0]
    next_mesh = latest["elements"] * 2, next_order
    return Comparison(tuple(history), next_mesh, "refinement_limit", trials)
