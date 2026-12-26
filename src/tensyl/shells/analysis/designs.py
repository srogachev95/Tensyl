"""Bounded design populations on a shared shell meridian."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, replace
from math import prod
from types import MappingProxyType
from typing import TYPE_CHECKING

import numpy as np

from tensyl.shells.analysis._batch_probe import peak_columns, prepare_queries, readings
from tensyl.shells.analysis._progressive import progressive
from tensyl.shells.analysis._stage_sweep import chunks
from tensyl.shells.analysis.population import (
    Rows,
    _check_index,
    population,
    rows,
    selection,
)
from tensyl.shells.drawing.loads import Case
from tensyl.shells.results.probe import Peak, Probe
from tensyl.shells.solve import sweep
from tensyl.shells.solve.newton import controls
from tensyl.shells.system import order_scan
from tensyl.shells.system.fourier import orders_tuple

if TYPE_CHECKING:
    import polars as pl

    from tensyl.shells.model import Model


@dataclass(slots=True)
class _Batch:
    ids: np.ndarray
    parts: dict[str, Rows]
    mass: np.ndarray
    error: np.ndarray

    def columns(self):
        return {
            "candidate": self.ids,
            **{
                f"{name}.{key}": data
                for name, block in self.parts.items()
                for key, data in block.dimensions.items()
            },
            "mass": self.mass,
            "valid": self.error == "",
            "diagnostic": self.error.tolist(),
        }


class DesignSweep:
    """One global candidate index across independently sized parts.

    Use Model.sweep to construct a sweep. A sweep owns only
    the input axes and section catalogs. Materialize results in chunks.
    """

    def __init__(self, model: Model, parts: Mapping[str, object]):
        self.model = model
        if not parts:
            raise ValueError("Choose at least one part to vary.")
        parts = {name: population(value) for name, value in parts.items()}
        for part, source in parts.items():
            if part not in model.assembly.parts:
                raise KeyError(f"Unknown part {part!r}. Choose from {tuple(model.assembly.parts)}.")
            if not prod(source.shape):
                raise ValueError(f"Design population for {part!r} is empty.")
        try:
            self.shape = np.broadcast_shapes(*(p.shape for p in parts.values()))
        except ValueError as exc:
            raise ValueError(
                "Part shapes must broadcast. Use separate axes for a product."
            ) from exc
        self.parts = MappingProxyType(dict(parts))

    def __len__(self) -> int:
        return prod(self.shape)

    def __repr__(self):
        return f"DesignSweep(parts={tuple(self.parts)}, shape={self.shape}, designs={len(self)})"

    def design(self, candidate: int) -> Model:
        """Reconstruct one complete model, including the original physical drawings."""
        _check_index(candidate, len(self))
        return self.model.with_walls(
            {
                part: selection(
                    source,
                    self.shape,
                    candidate,
                )
                for part, source in self.parts.items()
            }
        )

    def _batch(self, ids):
        mass = np.zeros(len(ids))
        error = np.full(len(ids), "", dtype=object)
        parts = {}
        shared = {}
        for name, part in self.model.assembly.parts.items():
            if name not in self.parts:
                mass += np.nan if part.mass is None else part.mass
                continue
            source = self.parts[name]
            if id(source) not in shared:
                shared[id(source)] = rows(source, self.shape, ids)
            data = shared[id(source)]
            parts[name] = data
            take = (error == "") & (data.diagnostic != "")
            error[take] = name + "." + data.diagnostic[take]
            mass += part.area * data.areal_mass
            for band in part.regions:
                density = band.wall.areal_mass
                mass += band.area(part) * (
                    (np.nan if density is None else density) - data.areal_mass
                )
        mass[error != ""] = np.nan
        return _Batch(ids, parts, mass, error)

    def candidates(self, *, start: int = 0, stop: int | None = None) -> pl.DataFrame:
        """Return IDs, namespaced dimensions, mass, validity and reason over [start,stop).

        Coordinates are C order. A missing density produces a null mass.
        valid refers only to the construction of a physical section.
        """
        import polars as pl

        if stop is None:
            stop = len(self)
        self._interval(start, stop)
        data = self._batch(np.arange(start, stop))
        return pl.DataFrame(data.columns(), nan_to_null=True)

    def _interval(self, start, stop):
        if type(start) is not int or type(stop) is not int or not 0 <= start < stop <= len(self):
            raise ValueError(f"Choose a nonempty candidate interval in [0, {len(self)}).")

    def chunks(self, cases=None, *, test=None, **options) -> Iterator[pl.DataFrame]:
        """Stream a single catalog in candidate order. Batch eligible order-zero cases."""
        if self.model.is_graph or test is not None:
            yield from chunks(self, cases, test=test, **options)
            return
        items = (cases,) if isinstance(cases, Case) else tuple(cases or ())
        if not items or any(not isinstance(c, Case) for c in items):
            raise ValueError("Supply at least one Case.")
        if self.model.assembly.patterned or options.get("loads") or any(c.loads for c in items):
            for c in items:
                self.model._check_case(replace(c, delta_temperature=0.0))
            yield from chunks(self, items, **options)
            return
        yield from self._batch_chunks(items, **options)

    def capability(self, test, *, preloads=None, **options):
        """Collect hardware tests over the same candidate IDs as service solves."""
        import polars as pl

        if not self.model.is_graph:
            raise ValueError("A hardware test needs explicit rings.")
        return pl.concat(self.chunks(preloads, test=test, **options), how="diagonal_relaxed")

    def _batch_chunks(
        self,
        cases: Case | Iterable[Case],
        *,
        probes: Mapping[str, Peak | Probe] | None = None,
        orders: Iterable[int] | None = None,
        candidates: Iterable[int] | None = None,
        size: int = 1024,
        start: int = 0,
        stop: int | None = None,
        steps: int = 1,
        max_iterations: int = 24,
        tolerance: float = 1e-8,
        accuracy=None,
        absolute=None,
        loads=None,
    ) -> Iterator[pl.DataFrame]:
        """Stream nonlinear order-zero solutions, at most size design/case pairs at a time.

        Vary cases fastest. Convergence and definiteness apply to each
        equilibrium individually. Missing data and failed solves keep their
        ID and diagnostic. Use design(i) to replay a selected design.
        """
        import polars as pl

        items = (cases,) if isinstance(cases, Case) else tuple(cases)
        if len({case.name for case in items}) != len(items):
            raise ValueError("Use unique case names within a sweep.")
        for case in items:
            # Expansion is checked on the actual candidate, not on the template.
            self.model._check_case(replace(case, delta_temperature=0.0))
        if type(size) is not int or size < 1:
            raise ValueError("Batch size must be a positive integer.")
        tolerance = controls(steps, max_iterations, tolerance)
        chosen = None
        if candidates is not None:
            if start != 0 or stop is not None:
                raise ValueError("Choose either candidate IDs or start and stop.")
            values = tuple(candidates)
            for i in values:
                _check_index(i, len(self))
            if not values or len(set(values)) != len(values):
                raise ValueError("Choose a nonempty sequence of unique candidate IDs.")
            chosen = np.asarray(values, dtype=int)
            stop = len(values)
        stop = len(self) if stop is None else stop
        self._interval(start, stop)
        probes = {} if probes is None else probes
        locations = prepare_queries(self.model, probes)
        columns = peak_columns(probes)
        reserved = {"candidate", "mass", "valid", "diagnostic"}
        for part, source in self.parts.items():
            keys = ("choice",) if isinstance(source, np.ndarray) else source.dimensions
            reserved.update(f"{part}.{key}" for key in keys)
        reserved.update(
            ("case", "iterations", "residual", "correction", "converged", "positive_definite")
        )
        orders = None if orders is None else orders_tuple(orders)
        # Support maps depend on the cases and orders alone. Check even a
        # free tilt in a later case before exposing the first chunk.
        constraints = order_scan.constraints(self.model, items, () if orders is None else orders)
        if orders is not None:
            reserved.update(("checked_orders", "nonpositive_orders", "orders_positive"))
        reserved.update(columns)
        if reserved.intersection(probes):
            raise ValueError(
                f"Probe names collide with columns {sorted(reserved.intersection(probes))}."
            )
        limit = stop * len(items)
        for first in range(start * len(items), limit, size):
            index = np.arange(first, min(first + size, limit))
            ids = index // len(items)
            batch = self._batch(ids if chosen is None else chosen[ids])
            positions = index % len(items)
            group = tuple(items[i] for i in positions)
            inputs = sweep.inputs(self.model, batch, group)
            state = sweep.run(
                self.model,
                inputs,
                orders,
                restrictions=(constraints[0], constraints[1][positions], *constraints[2:]),
                steps=steps,
                max_iterations=max_iterations,
                tolerance=tolerance,
            )
            results, missing = readings(self.model, locations, batch, inputs, state)
            ok = state.error == ""
            data = batch.columns()
            data.update(
                case=[c.name for c in group],
                converged=ok,
                iterations=state.iterations,
                residual=state.residual,
                correction=state.correction,
                positive_definite=[
                    bool(p) if valid else None for p, valid in zip(state.positive, ok, strict=True)
                ],
                diagnostic=[
                    str(e or gap).strip() for e, gap in zip(state.error, missing, strict=True)
                ],
            )
            data.update(results)
            schema = {"positive_definite": pl.Boolean, **columns}
            if orders is not None:
                known = ok & ~state.indeterminate
                checked = np.array(orders)
                failed = [
                    checked[row].tolist() if valid else None
                    for row, valid in zip(state.failed, known, strict=True)
                ]
                data["checked_orders"] = [orders if valid else None for valid in known]
                data["nonpositive_orders"] = failed
                data["orders_positive"] = [not bad if bad is not None else None for bad in failed]
                schema.update(
                    checked_orders=pl.List(pl.Int64),
                    nonpositive_orders=pl.List(pl.Int64),
                    orders_positive=pl.Boolean,
                )
                for j in np.flatnonzero(state.indeterminate):
                    data["diagnostic"][j] = (
                        data["diagnostic"][j] + " indeterminate_stability"
                    ).strip()
            # Release the displacement field before allocating the next chunk.
            del state, inputs, batch
            yield pl.DataFrame(data, nan_to_null=True, schema_overrides=schema)

    def solve(
        self,
        cases: Case | Iterable[Case],
        *,
        probes: Mapping[str, Peak | Probe] | None = None,
        orders: Iterable[int] | None = None,
        candidates: Iterable[int] | None = None,
        size: int = 1024,
        start: int = 0,
        stop: int | None = None,
        steps: int = 1,
        max_iterations: int | None = None,
        tolerance: float | None = None,
        accuracy=None,
        absolute=None,
        loads=None,
    ) -> pl.DataFrame:
        """Collect candidate, mass, convergence and requested scalar outputs in one table."""
        import polars as pl

        tables = list(
            self.chunks(
                cases,
                probes=probes,
                orders=orders,
                candidates=candidates,
                size=size,
                start=start,
                stop=stop,
                steps=steps,
                max_iterations=max_iterations
                if max_iterations is not None
                else (35 if self.model.is_graph else 24),
                tolerance=tolerance
                if tolerance is not None
                else (1e-9 if self.model.is_graph else 1e-8),
                accuracy=accuracy,
                absolute=absolute,
                loads=loads,
            ),
        )
        if all(t.schema == tables[0].schema for t in tables[1:]):
            return pl.concat(tables)
        return pl.concat(tables, how="diagonal_relaxed")

    def progressive(self, cases=None, **options):
        """Screen the entire population, then refine unsettled decisions and close pairs.

        Supply Accuracy levels, service probes with (lower, upper) constraints
        or a hardware test and its signed requirement. See design-sweeps.md.
        """
        return progressive(self, cases, **options)

    def refinement(
        self,
        cases: Case | Iterable[Case],
        *,
        candidates: Iterable[int],
        factors: Iterable[int] = (1, 2, 4),
        probes: Mapping[str, Peak | Probe] | None = None,
        orders: Iterable[int] | None = None,
        size: int = 8,
        steps: int = 1,
        max_iterations: int = 24,
        tolerance: float = 1e-8,
        accuracy=None,
        loads=None,
    ) -> pl.DataFrame:
        """Replay selected IDs at increasing meridional resolution, keeping all levels.

        Compare levels using the same queries and orders. Peaks can move.
        Changes are signed in the response units. A missing solve has no
        comparison. Agreement at two levels does not certify convergence.
        """
        import polars as pl

        factors = tuple(factors)
        if (
            len(factors) < 2
            or factors[0] != 1
            or any(type(f) is not int for f in factors)
            or any(b <= a for a, b in zip(factors, factors[1:], strict=False))
        ):
            raise ValueError("Choose increasing integer factors starting with 1.")
        ids = tuple(candidates)
        cases = (cases,) if isinstance(cases, Case) else tuple(cases)
        probes = {} if probes is None else probes
        orders = None if orders is None else tuple(orders)
        reserved = {
            "mesh_factor",
            "elements",
            "orders_changed",
            "sign_changed",
            *(name + ".change" for name in probes),
        }
        if (set(probes) | set(peak_columns(probes))) & reserved:
            raise ValueError("Reserved probe name in refinement study.")
        tables = []
        for f in factors:
            model = self.model if f == 1 else self.model.refine(f)
            population = model.sweep(self.parts)
            level = population.solve(
                cases,
                probes=probes,
                orders=orders,
                size=size,
                candidates=ids,
                steps=steps,
                max_iterations=max_iterations,
                tolerance=tolerance,
                accuracy=accuracy,
                loads=loads,
            )
            tables.append(
                level.with_columns(
                    pl.lit(f).alias("mesh_factor"),
                    pl.lit(len(model._mesh.indices)).alias("elements"),
                )
            )

        def changed(name):
            value = pl.col(name)
            ok = pl.col("converged")
            return (
                pl.when(ok & ok.shift(1)).then(value != value.shift(1)).over(["candidate", "case"])
            )

        verdict = "positive_definite" if orders is None else "orders_positive"
        changes = [changed(verdict).alias("sign_changed")]
        if orders is not None:
            changes.append(changed("nonpositive_orders").alias("orders_changed"))
        changes.extend(
            pl.when(pl.col("converged") & pl.col("converged").shift(1))
            .then(pl.col(name) - pl.col(name).shift(1))
            .over(["candidate", "case"])
            .alias(name + ".change")
            for name in probes
        )
        return pl.concat(tables, how="diagonal_relaxed").with_columns(changes)
