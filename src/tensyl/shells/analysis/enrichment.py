"""Residual-driven angular refinement of one equilibrium, at a fixed meridian."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import polars as pl

from tensyl.core._validation import nonnegative_number, positive_number
from tensyl.shells.analysis._matrix_free import TrialSpace
from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.results.evidence import Status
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
    trial = tuple(range(0, through + repeat * guard + 1, repeat))
    angles = max(shell.angles, 4 * (trial[-1] // repeat) + 1)
    metric = None
    history = []
    responses = []
    previous = {}
    added = []
    error = None
    for step in range(max_steps + 1):
        space = TrialSpace(state, trial, angles, metric=metric)
        metric = space.metric
        spectrum = space.spectrum()
        residual = space.equilibrium_residual
        values, peaks = readings(probes, state)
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
        history.append(
            dict(
                step=step,
                orders=list(state.model.orders),
                added=added,
                solver=state.solver,
                iterations=state.iterations,
                products=state.products,
                residual=state.residual,
                wider_residual=residual,
                settled=settled,
            )
        )
        if residual <= equilibrium_tolerance and settled:
            status = Status.BALANCED
            break
        added = _select(spectrum, through, add)
        if not added:
            status = Status.ORDER_LIMIT
            break
        if step == max_steps:
            status = Status.STEP_LIMIT
            break
        selected = sorted((*state.model.orders, *added))
        model = shell.base.fourier(
            orders=selected,
            enrichment=shell.enrichment,
            loads=shell.pattern_loads,
            angles=max(shell.angles, 4 * (selected[-1] // repeat) + 1),
        )
        previous = values
        try:
            state = model.solve(
                state.case,
                loads=state.loads,
                geometry=state.geometry,
                solver=solver,
                tolerance=tolerance,
                initial=None if state.geometry == "linear" else state,
            )
        except ConvergenceError as exc:
            status = Status.SOLVE_FAILED
            error = f"Adding orders {added}: {exc}"
            break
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
        pl.DataFrame(history, schema_overrides={"added": pl.List(pl.Int64)}),
        spectrum,
        pl.DataFrame(responses, orient="row", schema=response_schema),
        error,
    )
