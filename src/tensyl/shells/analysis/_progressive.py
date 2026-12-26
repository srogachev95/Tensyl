"""Progressive sizing against a common load envelope at fixed drawing IDs."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

import numpy as np

from tensyl.shells.analysis.accuracy import Accuracy
from tensyl.shells.analysis.capability import (
    bracket_change,
    interval,
    path_evidence,
    progress,
    search_reading,
    test_limit,
    verdict,
)
from tensyl.shells.drawing.loads import Case
from tensyl.shells.results.sizing import ALLOWANCE, separation, service_decision

if TYPE_CHECKING:
    import polars as pl


@dataclass(frozen=True)
class Selection:
    """Every attempted case, final decisions and matched objective differences.

    best is the lowest-ID verified candidate at the best computed objective.
    winner is withheld for a tie, unseparated comparison or pending challenger.
    provisional is the apparent leader with usable readings when winner is withheld.
    """

    history: pl.DataFrame
    summary: pl.DataFrame
    comparisons: pl.DataFrame
    best: int | None
    winner: int | None
    provisional: int | None = None


def _finite(x):
    return x is not None and np.isfinite(x)


def _assess(rows, objective, bounds, maximize, level, required):
    """Apply all constraints to every case and take the adverse objective."""
    if not all(r["valid"] for r in rows):
        return "invalid", None, None, False
    scores = []
    failed = False
    ready = True
    close = False
    for row in rows:
        if row.get("status") == "error":
            ready = False
        for name, (lo, hi) in bounds.items():
            for sign, target, suffix in ((1, lo, "lower"), (-1, hi, "upper")):
                if target is not None:
                    decision = service_decision(row, name, sign, target, level.output)
                    row[name + "." + suffix] = decision
                    failed |= decision == "fail"
                    ready &= decision == "pass"
                    close |= decision == "pending"
        if required is not None:
            failed |= row.get("requirement") == "fail"
            ready &= row.get("requirement") == "pass"
        score = row.get(objective)
        if _finite(score):
            scores.append((score, row["case"]))
        if objective == "capacity":
            ready &= row.get("test_quality") == "settled" and bool(row.get("bracket"))
        elif objective != "mass":
            if objective + ".quality" in row:
                ready &= row[objective + ".quality"] == "settled"
            else:
                ready &= row["converged"] and row.get("equilibrium_orders", [0]) == [0]
        elif required is None and not bounds:
            ready &= row["converged"]
    value, case = (min if maximize else max)(scores) if len(scores) == len(rows) else (None, None)
    status = "failed" if failed else "verified" if ready and value is not None else "pending"
    return status, value, case, bool(close)


def progressive(
    sweep,
    cases=None,
    *,
    levels=None,
    probes=None,
    constraints=None,
    objective="mass",
    maximize=False,
    test=None,
    required=None,
    candidates=None,
    loads=None,
    size=32,
    comparison_atol=0.0,
    budget=None,
    **options,
):
    """Minimize the largest objective over cases, or maximize the smallest.

    constraints maps each required service reading to (lower,upper), with
    None for an open side. A hardware test uses the cases as preloads and
    required as the signed added load or, for a chain, proportional factor.
    capacity is the magnitude of an observed event. Check test_quality before
    using its estimate. A tested bound
    never fills this column. budget counts candidate evaluations across
    levels and must allow the entire first screen.
    """

    levels = _levels(levels)
    probes, bounds = _criteria(
        sweep, comparison_atol, options, probes, constraints, test, objective, required, cases
    )
    cases, loads, ids = _population(sweep, cases, loads, candidates, budget)
    history = []
    latest: dict[int, dict[str, Any]] = {}
    comparisons = []
    previous: dict[int, dict[str, Any]] = {}
    reasons = dict.fromkeys(ids, "screen")
    work = ids
    leader = None
    sign = -1 if maximize else 1
    for index, level in enumerate(levels):
        if index and test is None:
            level = replace(level, min_pairs=level.max_pairs)
        if not work:
            break
        if budget is not None:
            budget -= len(work)
        result = _evaluate(
            sweep, cases, work, loads, size, level, options, test, probes, required, objective
        )
        group = _group(result, work, test, objective, required, index, reasons, level, history)
        _assess_group(
            latest, work, group, objective, bounds, maximize, level, required, cases, test, index
        )

        def rank(i):
            x = latest[i]["objective"]
            return (sign * x if _finite(x) else np.inf, i)

        active = [i for i in ids if latest[i]["decision"] in ("verified", "pending")]
        verified = [i for i in active if latest[i]["decision"] == "verified"]
        leader = min(verified, key=rank, default=None)
        front = leader if leader is not None else min(active, key=rank, default=None)
        tied, evaluated = _compare(
            front,
            work,
            active,
            latest,
            previous,
            objective,
            comparison_atol,
            level,
            index,
            comparisons,
        )
        previous = {i: latest[i] for i in evaluated}
        reasons = {}
        pending = any(latest[j]["decision"] == "pending" for j in active)
        if not pending and (objective == "mass" or not tied):
            # More angular modes cannot break an exact tie in drawing mass.
            break
        for i in active:
            if latest[i]["decision"] == "pending":
                reasons[i] = "pending"
            elif i in tied:
                reasons[i] = "comparison"
            elif latest[i]["near"]:
                reasons[i] = "near_limit"
            elif objective != "mass" or (pending and i == front):
                reasons[i] = "reference"
        # Resolve close competitors at the same level. Never remove a
        # pending design from the final summary when the budget runs out.
        work = sorted(reasons, key=lambda i: (reasons[i] == "reference", rank(i)))
        if budget is not None:
            work = work[:budget]
        if set(work) & tied and not tied.issubset(work):
            work = [i for i in work if i not in tied]
        if not work:
            break
    return _selection(
        leader, active, latest, objective, rank, comparison_atol, comparisons, ids, history
    )


def _chain(sweep, test, cases, required, *, candidates, loads, size, accuracy, **options):
    import polars as pl

    rows = []
    for i in candidates:
        stock = sweep.candidates(start=i, stop=i + 1).row(0, named=True)
        for case in cases:
            row = dict(stock, case=case.name, converged=False, status="invalid")
            rows.append(row)
            if not stock["valid"]:
                continue
            try:
                run = sweep.design(i).buckling(
                    test,
                    preload=case,
                    preload_loads=loads.get(case.name, ()),
                    required_factor=required,
                    accuracy=accuracy,
                    **options,
                )
                mode = getattr(run, "upper_check", None)
                row.update(
                    governing=mode.dominant_order if mode else getattr(run, "order", None),
                    status=run.status,
                    critical=run.factor,
                    requirement=run.requirement,
                    bound=run.bound,
                    trial_orders=list(run.orders),
                    path_evidence=path_evidence(run.convergence),
                    **search_reading(run.convergence),
                    bracket=None if run.upper is None else [run.lower, run.upper],
                    converged=bool(run.convergence and run.convergence.resolved),
                    harmonic_status=run.convergence.status if run.convergence else "unchecked",
                    rejected=len(run.rejected),
                    samples=run.sample_count if hasattr(run, "sample_count") else len(run.samples),
                )
            except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
                row.update(status="error", diagnostic=str(exc))
    return pl.DataFrame(rows, infer_schema_length=None)


def _levels(levels):
    levels = tuple(
        (Accuracy(max_pairs=2, max_order=12), Accuracy(max_pairs=6, max_order=24), Accuracy())
        if levels is None
        else levels
    )
    if not levels or not all(isinstance(x, Accuracy) for x in levels):
        raise ValueError("Supply a nonempty sequence of Accuracy levels.")
    for a, b in zip(levels[:-1], levels[1:], strict=True):
        if (
            a.max_pairs > b.max_pairs
            or a.max_order > b.max_order
            or a.enrichment != b.enrichment
            or (a.max_pairs, a.max_order) == (b.max_pairs, b.max_order)
        ):
            raise ValueError("Increase the angular budget on the same basis policy.")
    return levels


def _criteria(
    sweep, comparison_atol, options, probes, constraints, test, objective, required, cases
):
    if not _finite(comparison_atol) or comparison_atol < 0:
        raise ValueError("Use a nonnegative comparison tolerance.")
    if "orders" in options or "accuracy" in options:
        raise ValueError("Use levels to select the angular budget.")
    probes = probes or {}
    bounds = constraints or {}
    for key, (low, high) in bounds.items():
        if (
            (low is None and high is None)
            or any(not _finite(v) for v in (low, high) if v is not None)
            or (low is not None and high is not None and low > high)
        ):
            raise ValueError(f"Invalid bounds for {key}.")
    if test is None:
        if (
            cases is None
            or required is not None
            or not (set(bounds) | {objective}) <= probes.keys() | {"mass"}
        ):
            raise ValueError("Choose cases and named service outputs or mass.")
    elif (
        probes
        or bounds
        or objective not in ("mass", "capacity")
        or (objective == "mass" and required is None)
    ):
        raise ValueError("Choose capacity or a mass objective with a test requirement.")
    if test is not None:
        limit = test_limit(test) if sweep.model.is_graph else options.get("max_factor", 1.0)
        progress(required, limit)
        if options.get("method", "nonlinear") != "nonlinear":
            raise ValueError("Capacity decisions need a nonlinear test.")
    return probes, bounds


def _population(sweep, cases, loads, candidates, budget):
    if isinstance(cases, Case):
        cases = (cases,)
    cases = tuple(cases) if cases is not None else (Case(name="unloaded"),)
    if not cases or len({c.name for c in cases}) != len(cases):
        raise ValueError("Choose distinct case names.")
    loads = {k: tuple(v) for k, v in (loads or {}).items()}
    if set(loads) - {c.name for c in cases}:
        raise ValueError("Unknown case in loads.")
    ids = list(range(len(sweep)) if candidates is None else candidates)
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Supply distinct candidate IDs.")
    if budget is not None and (type(budget) is not int or budget < len(ids)):
        raise ValueError("Budget for the full first screen.")
    return cases, loads, ids


def _evaluate(sweep, cases, work, loads, size, level, options, test, probes, required, objective):
    opts = dict(candidates=work, loads=loads, size=size, accuracy=level, **options)
    if test is None:
        result = sweep.solve(cases, probes=probes, **opts)
    elif sweep.model.is_graph:
        result = sweep.capability(
            test, preloads=cases, required=required if objective != "capacity" else None, **opts
        )
    else:
        result = _chain(sweep, test, cases, required if objective != "capacity" else None, **opts)
    return result


def _group(result, work, test, objective, required, index, reasons, level, history):
    group = {i: [] for i in work}
    for row in result.iter_rows(named=True):
        i = row["candidate"]
        if test is not None:
            critical = row.get("critical")
            if critical is None and row.get("bracket"):
                critical = row.get("test_estimate")
            row["capacity"] = abs(critical) if _finite(critical) else None
            if objective == "capacity" and required is not None:
                if (
                    _finite(critical)
                    and row.get("bracket")
                    and row.get("test_quality") == "settled"
                    and required * critical > 0
                ):
                    row["requirement"] = verdict(
                        required, None, row["bracket"], row["path_evidence"]
                    )
                else:
                    row["requirement"] = "unresolved"
        row.update(
            level=index, reason=reasons[i], max_order=level.max_order, max_pairs=level.max_pairs
        )
        group[i].append(row)
        history.append(row)
    return group


def _assess_group(
    latest, work, group, objective, bounds, maximize, level, required, cases, test, index
):
    for i in work:
        rows = group[i]
        status, value, case, near = _assess(rows, objective, bounds, maximize, level, required)
        if len(rows) != len(cases):
            status = "pending"
        branch = next(
            (
                str(
                    (
                        r.get("test_modes", r.get("governing", r.get("orders"))),
                        r.get(objective + ".member"),
                        r.get(objective + ".fiber"),
                    )
                )
                for r in rows
                if r["case"] == case
            ),
            None,
        )
        retained = next(
            (
                r.get("trial_orders", r.get("equilibrium_orders", [0]))
                for r in rows
                if r["case"] == case
            ),
            None,
        )
        governing = next((r for r in rows if r["case"] == case), {})
        bracket = governing.get("bracket")
        usable = all(r.get("status") not in ("invalid", "error", "invalid_inventory") for r in rows)
        if test is not None:
            usable &= all(_finite(r.get("tested_bound")) or bool(r.get("bracket")) for r in rows)
        else:
            usable &= all(_finite(r.get(key)) for r in rows for key in bounds)
        latest[i] = dict(
            candidate=i,
            level=index,
            decision=status,
            objective=value,
            case=case,
            near=near,
            branch=branch,
            retained=retained,
            usable=usable and _finite(value),
            bracket=list(interval(bracket)) if bracket else None,
            endpoint_change=bracket_change(governing.get("path_evidence") or []),
            equilibrium=governing.get("equilibrium_orders", [0]),
        )


def _compare(
    front, work, active, latest, previous, objective, comparison_atol, level, index, comparisons
):
    tied = set()
    evaluated = set(work)
    if front is not None and front in evaluated:
        for i in active:
            if i == front or i not in evaluated:
                continue
            a, b = latest[front], latest[i]
            x, y = a["objective"], b["objective"]
            if not _finite(x) or not _finite(y):
                continue
            diff = y - x
            old = None
            same = False
            if i in previous and front in previous:
                c, d = previous[front], previous[i]
                if _finite(c["objective"]) and _finite(d["objective"]):
                    old = d["objective"] - c["objective"]
                    same = all(
                        u["branch"] == v["branch"]
                        and u["case"] == v["case"]
                        and (
                            u["retained"] == v["retained"] == [0]
                            or set(v["retained"] or ()) < set(u["retained"] or ())
                        )
                        and (
                            u["equilibrium"] == v["equilibrium"] == [0]
                            or set(v["equilibrium"] or ()) < set(u["equilibrium"] or ())
                        )
                        for u, v in ((a, c), (b, d))
                    )
            change = abs(diff - old) if old is not None else None
            tolerance = comparison_atol
            stable = objective == "mass"
            separate = stable and abs(diff) > tolerance
            if objective != "mass" and same and old is not None:
                stable, separate, tolerance = separation(
                    (x, y),
                    (previous[front]["objective"], previous[i]["objective"]),
                    comparison_atol,
                    level.output,
                )
                if objective == "capacity":
                    low, high = sorted((a, b), key=lambda u: u["objective"])
                    if all(u["bracket"] and u["endpoint_change"] is not None for u in (a, b)):
                        reserve = comparison_atol + ALLOWANCE * (
                            a["endpoint_change"] + b["endpoint_change"]
                        )
                        separate &= high["bracket"][0] - low["bracket"][1] > reserve
                    else:
                        separate = False
            if not separate:
                tied.update((front, i))
            comparisons.append(
                dict(
                    level=index,
                    reference=front,
                    candidate=i,
                    difference=diff,
                    previous=old,
                    change=change,
                    tolerance=tolerance,
                    stable=stable,
                    separated=separate,
                )
            )
    return tied, evaluated


def _selection(leader, active, latest, objective, rank, comparison_atol, comparisons, ids, history):
    import polars as pl

    winner = leader
    if leader is not None:
        for i in active:
            if i == leader:
                continue
            b = latest[i]
            if (
                objective == "mass"
                and _finite(b["objective"])
                and rank(i)[0] > rank(leader)[0] + comparison_atol
            ):
                continue
            pair = next(
                (
                    p
                    for p in reversed(comparisons)
                    if p["reference"] == leader and p["candidate"] == i
                ),
                None,
            )
            if (
                b["decision"] != "verified"
                or pair is None
                or not pair["separated"]
                or pair["level"] != latest[leader]["level"]
                or pair["level"] != b["level"]
            ):
                winner = None
                break
    provisional = min((i for i in active if latest[i]["usable"]), key=rank, default=None)
    for i in ids:
        latest[i]["provisional"] = winner is None and i == provisional
        latest[i]["winner"] = i == winner
    return Selection(
        pl.DataFrame(history, infer_schema_length=None),
        pl.DataFrame([latest[i] for i in ids]),
        pl.DataFrame(comparisons, infer_schema_length=None),
        leader,
        winner,
        provisional if winner is None else None,
    )
