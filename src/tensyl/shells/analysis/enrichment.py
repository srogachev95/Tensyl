"""Residual-driven angular refinement of one equilibrium, at a fixed meridian."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import polars as pl

from tensyl.core._validation import nonnegative_number, positive_number
from tensyl.shells.analysis._matrix_free import TrialSpace
from tensyl.shells.analysis.refine import refine
from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.results.evidence import Evidence, Status
from tensyl.shells.results.probe import Peak, Probe, readings

if TYPE_CHECKING:
    from tensyl.shells.solution import Solution


@dataclass(frozen=True, slots=True, eq=False)
class Enrichment:
    """Evidence for a finite angular refinement, including the last successful solve.

    balanced means that the checked orders, and the last change of
    all requested readings, met their respective tolerances. It makes no
    claim about other harmonics, a stability mode or meridian resolution.
    """

    status: Status
    solution: Solution = field(repr=False)
    history: pl.DataFrame = field(repr=False)
    spectrum: pl.DataFrame = field(repr=False)
    responses: pl.DataFrame = field(repr=False)
    error: str | None = None


def _select(spectrum, through, add):
    """Start with the worst free equation. Fill the batch by elastic work."""
    available = spectrum.filter(~pl.col("retained") & (pl.col("order") <= through))
    if not available.height:
        return []
    first = available.sort(["residual", "order"], descending=[True, False])["order"][0]
    rest = available.filter(pl.col("order") != first).sort(
        ["correction_energy", "order"], descending=[True, False]
    )
    return sorted([first, *rest["order"].head(add - 1).to_list()])


def _targets(probes, atol, through, repeat):
    probes = {} if probes is None else probes
    if not isinstance(probes, Mapping) or any(
        not isinstance(k, str) or not k.strip() or not isinstance(v, (Probe, Peak))
        for k, v in probes.items()
    ):
        raise TypeError("Supply a mapping of names to Probe or Peak objects.")
    for request in probes.values():
        if (
            isinstance(request, Peak)
            and request.angles is not None
            and request.angles < 4 * (through // repeat) + 1
        ):
            raise ValueError("Increase the peak angles to cover the full enrichment range.")
    atol = {} if atol is None else atol
    if not isinstance(atol, Mapping) or not atol.keys() <= probes.keys():
        raise ValueError("Use an atol mapping keyed by the requested response names.")
    floors = {k: nonnegative_number(atol.get(k, 0.0), name=k) for k in probes}
    return probes, floors


def _limits(shell, through, guard, add, max_steps, solver, rtol, tolerance, equilibrium_tolerance):
    repeat = shell.repeats
    for name, k in (("guard", guard), ("add", add), ("max_steps", max_steps), ("through", through)):
        if type(k) is not int or k < 1:
            raise ValueError(f"Use a positive integer for {name}.")
    if through < shell.orders[-1] or through % repeat:
        raise ValueError(f"Use through >= {shell.orders[-1]} and a multiple of {repeat}.")
    if solver not in ("direct", "krylov"):
        raise ValueError("Choose solver='direct' or 'krylov'.")
    for name, value in (
        ("rtol", rtol),
        ("tolerance", tolerance),
        ("equilibrium_tolerance", equilibrium_tolerance),
    ):
        if positive_number(value, name=name) >= 1.0:
            raise ValueError(f"Use {name} below one.")


def enrich(
    state,
    through,
    guard,
    add,
    max_steps,
    probes,
    rtol,
    atol,
    equilibrium_tolerance,
    tolerance,
    solver,
):
    """Re-evaluate the true residual on a larger fixed test interval at every step."""
    shell = state.model
    repeat = shell.repeats
    _limits(shell, through, guard, add, max_steps, solver, rtol, tolerance, equilibrium_tolerance)
    probes, floors = _targets(probes, atol, through, repeat)
    trial = tuple(range(0, through + repeat * guard + 1, repeat))
    angles = max(shell.angles, 4 * (trial[-1] // repeat) + 1)
    responses = []
    previous = {}
    error = None

    def evaluate(step, prior, index):
        nonlocal error
        current, metric, added = state, None, []
        if prior is not None:
            current, metric, spectrum, _ = prior
            added = _select(spectrum, through, add)
            if not added:
                return None
            selected = sorted((*current.model.orders, *added))
            model = shell.base.fourier(
                orders=selected,
                enrichment=shell.enrichment,
                loads=shell.pattern_loads,
                angles=max(shell.angles, 4 * (selected[-1] // repeat) + 1),
            )
            try:
                current = model.solve(
                    current.case,
                    loads=current.loads,
                    geometry=current.geometry,
                    solver=solver,
                    tolerance=tolerance,
                    initial=None if current.geometry == "linear" else current,
                )
            except ConvergenceError as exc:
                error = f"Adding orders {added}: {exc}"
                return None
        space = TrialSpace(current, trial, angles, metric=metric)
        row = Evidence(
            step=step,
            orders=current.model.orders,
            added=added,
            solver=current.solver,
            iterations=current.iterations,
            products=current.products,
            residual=current.residual,
            wider_residual=space.equilibrium_residual,
        )
        return current, space.metric, space.spectrum(), row

    def compare(step, sample, prior):
        nonlocal previous
        current, _, _, row = sample
        values, peaks = readings(probes, current)
        settled = True
        for name, value in values.items():
            p = peaks.get(name, probes[name])
            old = previous.get(name)
            delta = None if old is None else value - old
            ok = old is not None and abs(value - old) <= floors[name] + rtol * max(
                abs(value), abs(old)
            )
            settled &= ok
            responses.append(
                (step, name, value, delta, ok, p.part, p.u, p.theta, p.side, p.region, p.fiber)
            )
        previous = values
        row["settled"] = settled
        return row

    def balanced(row):
        return row["wider_residual"] <= equilibrium_tolerance and row["settled"]

    (state, _, spectrum, row), history = refine(
        range(max_steps + 1), evaluate, compare, stop=balanced
    )
    if error is not None:
        status = Status.SOLVE_FAILED
    elif balanced(row):
        status = Status.BALANCED
    elif not _select(spectrum, through, add):
        status = Status.ORDER_LIMIT
    else:
        status = Status.STEP_LIMIT
    response_schema = {
        "step": pl.Int64,
        "name": pl.String,
        "value": pl.Float64,
        "change": pl.Float64,
        "settled": pl.Boolean,
        "part": pl.String,
        "u": pl.Float64,
        "theta": pl.Float64,
        "side": pl.String,
        "region": pl.String,
        "fiber": pl.String,
    }
    return Enrichment(
        status,
        state,
        pl.DataFrame([r.to_dict() for r in history], schema_overrides={"added": pl.List(pl.Int64)}),
        spectrum,
        pl.DataFrame(responses, orient="row", schema=response_schema),
        error,
    )
