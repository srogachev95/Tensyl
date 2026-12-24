"""Progressive sizing against a common load envelope at fixed drawing IDs."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

import numpy as np

from tensyl.shells.accuracy import Accuracy
from tensyl.shells.capability import path_evidence, progress, test_limit, verdict
from tensyl.shells.loads import Case

if TYPE_CHECKING:
    import polars as pl


@dataclass(frozen=True)
class Selection:
    """Every attempted case, final decisions and matched objective differences.

    best is the lowest-ID verified candidate at the best computed objective.
    winner is withheld for a tie, unseparated comparison or pending challenger.
    """

    history: pl.DataFrame
    summary: pl.DataFrame
    comparisons: pl.DataFrame
    best: int | None
    winner: int | None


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
            value = row.get(name)
            ok = (
                row.get(name + ".status") == "resolved"
                if name + ".status" in row
                else row["converged"]
            )
            if not ok or not _finite(value):
                ready = False
                continue
            for sign, target in ((1, lo), (-1, hi)):
                if target is not None:
                    gap = sign * (value - target)
                    close |= abs(gap) <= level.output * max(abs(value), abs(target))
                    failed |= gap < 0
        if required is not None:
            failed |= row.get("requirement") == "fail"
            ready &= row.get("requirement") == "pass"
        score = row.get(objective)
        if _finite(score):
            scores.append((score, row["case"]))
        if objective != "mass":
            ready &= (
                row.get(objective + ".status") == "resolved"
                if objective + ".status" in row
                else row["converged"]
            )
        state = row.get("harmonic_status", "fixed")
        ready &= state == "resolved_on_mesh" or (
            state == "fixed" and row.get("equilibrium_orders", [0]) == [0] and required is None
        )
        if not row["converged"] and row.get("status") != "unresolved_output":
            ready = False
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
    capacity means magnitude of the first resolved event. A tested bound
    never fills this column. budget counts candidate evaluations across
    levels and must allow the entire first screen.
    """
    import polars as pl

    from tensyl.shells._stage_sweep import StageDesigns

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
        limit = (
            test_limit(test) if isinstance(sweep, StageDesigns) else options.get("max_factor", 1.0)
        )
        progress(required, limit)
        if options.get("method", "nonlinear") != "nonlinear":
            raise ValueError("Capacity decisions need a nonlinear test.")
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
        opts = dict(candidates=work, loads=loads, size=size, accuracy=level, **options)
        if test is None:
            result = sweep.solve(cases, probes=probes, **opts)
        elif isinstance(sweep, StageDesigns):
            result = sweep.capability(
                test, preloads=cases, required=required if objective != "capacity" else None, **opts
            )
        else:
            result = _chain(
                sweep, test, cases, required if objective != "capacity" else None, **opts
            )
        group = {i: [] for i in work}
        for row in result.iter_rows(named=True):
            i = row["candidate"]
            if test is not None:
                critical = row.get("critical")
                row["capacity"] = abs(critical) if _finite(critical) else None
                if objective == "capacity" and required is not None:
                    if (
                        _finite(critical)
                        and row.get("bracket")
                        and row.get("converged")
                        and required * row["critical"] > 0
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
        for i in work:
            rows = group[i]
            status, value, case, near = _assess(rows, objective, bounds, maximize, level, required)
            if len(rows) != len(cases):
                status = "pending"
            branch = next(
                (
                    str(
                        (
                            r.get("governing", r.get("orders")),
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
            latest[i] = dict(
                candidate=i,
                level=index,
                decision=status,
                objective=value,
                case=case,
                near=near,
                branch=branch,
                retained=retained,
            )

        def rank(i):
            x = latest[i]["objective"]
            return (sign * x if _finite(x) else np.inf, i)

        active = [i for i in ids if latest[i]["decision"] in ("verified", "pending")]
        verified = [i for i in active if latest[i]["decision"] == "verified"]
        leader = min(verified, key=rank, default=None)
        front = leader if leader is not None else min(active, key=rank, default=None)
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
                                or len(u["retained"] or ()) > len(v["retained"] or ())
                            )
                            for u, v in ((a, c), (b, d))
                        )
                change = abs(diff - old) if old is not None else None
                tolerance = comparison_atol + level.output * max(abs(x), abs(y))
                stable = objective == "mass" or (
                    same and change is not None and change <= tolerance
                )
                separate = stable and abs(diff) > max(
                    comparison_atol if objective == "mass" else tolerance, change or 0.0
                )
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
        previous = {i: latest[i] for i in evaluated}
        reasons = {}
        pending = any(latest[j]["decision"] == "pending" for j in active)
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
    winner = leader
    if leader is not None:
        x = latest[leader]["objective"]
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
    return Selection(
        pl.DataFrame(history, infer_schema_length=None),
        pl.DataFrame([latest[i] for i in ids]),
        pl.DataFrame(comparisons, infer_schema_length=None),
        leader,
        winner,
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
                    bracket=None if run.upper is None else [run.lower, run.upper],
                    converged=bool(run.convergence and run.convergence.resolved),
                    harmonic_status=run.convergence.status if run.convergence else "unchecked",
                    rejected=len(run.rejected),
                    samples=len(run.samples),
                )
            except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
                row.update(status="error", diagnostic=str(exc))
    return pl.DataFrame(rows, infer_schema_length=None)
