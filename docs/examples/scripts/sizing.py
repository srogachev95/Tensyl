"""Size an illustrative joined tank. Use --output to save tables and an inspection file.

All inputs are SI unless noted. The limits and shop rules below are example
study choices. No material allowable or flight knockdown is implied.
"""

from __future__ import annotations

import argparse
from dataclasses import replace
from functools import lru_cache
from pathlib import Path
from time import perf_counter

import numpy as np
import polars as pl
from scipy.optimize import LinearConstraint, minimize

import tensyl as ts
from tensyl import study

proof = ts.Case(name="proof", pressure=180000)
vacuum = ts.Case(name="vacuum", pressure=-42000)
limit = 105e6
required = 1.10
check_load = replace(vacuum, name="factored", pressure=vacuum.pressure * required)


def targets(count=4):
    return {
        **{
            part: ts.Peak(part, "von_mises", samples_per_element=count)
            for part in ("aft", "barrel", "forward")
        },
        **{
            rib: ts.Peak("barrel", "axial_stress", member=rib, samples_per_element=count)
            for rib in ("stringer", "ring")
        },
    }


def population(n=16):
    drawing = study.prepare(study.parse(study.example("tank")))
    model = drawing.base.remesh(elements={"aft": n, "barrel": 2 * n, "forward": n})
    shell = drawing.sections["grid"].wall
    skin = drawing.sections["sheet"].wall
    head, t, h, strings, bays = (
        x.ravel()
        for x in np.meshgrid(
            [0.002, 0.0025, 0.003, 0.0035],
            [0.0016, 0.0018, 0.002, 0.0022, 0.0024],
            [0.018, 0.021, 0.024, 0.027, 0.030],
            [84, 132, 168, 204, 240],
            [22, 26, 30, 34],
            indexing="ij",
        )
    )
    heads = ts.SkinSweep(skin, thickness=head)
    barrels = ts.OrthogridSweep(
        shell,
        skin_thickness=t,
        total_height=h,
        stringer_pitch=2 * np.pi * 1.5 / strings,
        ring_pitch=4 / bays,
    )
    trade = model.designs({"aft": heads, "forward": heads, "barrel": barrels})
    buildable = (
        ((h - t) <= 14 * 0.002 + 1e-15) & (abs(head - t) <= 0.001 + 1e-15) & (strings % 6 == 0)
    )
    return trade, pl.DataFrame(
        {
            "candidate": np.arange(len(trade)),
            "buildable": buildable,
            "stringers": strings,
            "bays": bays,
        }
    )


def screen(trade, drawing, *, size=32):
    """Keep every stock row. Run the vacuum screen only after proof and shop checks."""
    probes = targets()

    def stage(case, ids):
        data = trade.solve(case, candidates=ids, probes=probes, size=size, orders=range(81))
        maximum = pl.max_horizontal([pl.col(k).abs() for k in probes])
        complete = (
            pl.col("converged")
            & pl.col("orders_positive").is_not_null()
            & (pl.col("diagnostic") == "")
        )
        passed = pl.col("orders_positive") & (maximum <= limit)
        return data.select(
            "candidate",
            pl.when(complete).then(passed).alias(case.name),
            maximum.alias(case.name + ".peak"),
            pl.col("diagnostic").alias(case.name + ".diagnostic"),
            pl.col("nonpositive_orders").alias(case.name + ".orders"),
        )

    stock = trade.candidates().join(drawing, on="candidate", validate="1:1")
    tested = stage(proof, stock.filter("buildable")["candidate"])
    stock = stock.join(tested, on="candidate", how="left", validate="1:1")
    ids = stock.filter("proof")["candidate"]
    if len(ids) == 0:
        raise ArithmeticError("No stock candidate passed proof. Inspect the shop and load limits.")
    ranked = stock.join(stage(check_load, ids), on="candidate", how="left", validate="1:1")
    return ranked.sort("mass", "candidate")


def replay(model, *, samples=10):
    """Recheck both paths on a finer model, including the first loss under vacuum."""
    controls = dict(orders=range(161), intervals=10, tolerance=1.0e-8)
    first = model.buckling(proof, **controls)
    if first.upper is not None:
        raise ArithmeticError(f"Loss on the proof path at factor {first.factor}.")
    service = first.lower_state
    outside = model.solve(check_load)
    loss = model.buckling(vacuum, max_factor=1.8, rtol=1.0e-5, **controls)
    if loss.order is None:
        raise ArithmeticError(f"Check vacuum search coverage or competing modes: {loss.status}.")
    queries = targets(samples)
    peak = max(abs(p(state)) for p in queries.values() for state in (service, outside))
    print(
        f"{model.assembly.mass:.4f} kg, peak {peak / 1.0e6:.5f} MPa, "
        f"vacuum [{loss.lower:.7f}, {loss.upper:.7f}], order {loss.order}"
    )
    for report in (
        service.resolution(samples_per_element=samples),
        outside.resolution(samples_per_element=samples),
        loss.modes[0].resolution(),
    ):
        print(report[1].response, report[1].p_over_response, report[1].findings)
    return service, outside, loss, peak


def refine(model):
    """Local sizing in mm at fixed counts. Hold both heads to one gauge."""
    variables = (
        "aft.thickness",
        "forward.thickness",
        "barrel.skin_thickness",
        "barrel.total_height",
    )
    map_to_wall = 1.0e-3 * np.array([[1, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])

    def change(x):
        return model.resize(dict(zip(variables, map_to_wall @ x, strict=True)))

    history = []

    @lru_cache(1)
    def evaluate(x):
        m = change(x)
        mass = m.assembly.mass
        dm = m.mass_gradient()
        df = np.array([dm[k] for k in variables]) @ map_to_wall
        state = m.solve(proof)
        probes = {key: p.find(state)[1] for key, p in targets(6).items()}
        deriv = state.linearize(probes, wrt=variables)
        values = deriv.values
        stress = np.abs(values)
        ds = np.sign(values)[:, None] * deriv.jacobian @ map_to_wall
        critical = m.buckling(
            vacuum, orders=range(61), max_factor=1.75, intervals=5, rtol=1.0e-6, tolerance=1.0e-8
        )
        if critical.status != "bracketed":
            raise ArithmeticError(f"Unresolved design {x}: {critical.status}")
        branch = critical.linearize(wrt=variables)
        dl = np.array([branch.gradient[k] for k in variables]) @ map_to_wall
        history.append(
            dict(
                head=x[0],
                skin=x[1],
                height=x[2],
                mass=mass,
                peak=max(stress),
                order=branch.order,
                factor=branch.factor,
            )
        )
        inequalities = np.r_[1 - stress / limit, branch.factor / required - 1]
        gradient = np.vstack((-ds / limit, dl / required))
        return (mass / 500, df / 500), inequalities, gradient

    start = np.array([model.dimensions[k] for k in variables[1:]]) * 1000
    result = minimize(
        lambda x: evaluate(tuple(x))[0],
        start,
        jac=True,
        method="SLSQP",
        bounds=[(2.0, 3.5), (1.6, 2.4), (18.0, 30.0)],
        constraints=[
            LinearConstraint([[1, -1, 0], [0, -1, 1]], [-1, -np.inf], [1, 28]),
            dict(
                type="ineq",
                fun=lambda x: evaluate(tuple(x))[1],
                jac=lambda x: evaluate(tuple(x))[2],
            ),
        ],
        options={"ftol": 1.0e-8, "maxiter": 25},
    )
    if not result.success:
        raise RuntimeError(result.message)
    return change(result.x), pl.DataFrame(history)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="Write stock, trials and the selected stock model here"
    )
    args = parser.parse_args()
    start = perf_counter()
    trade, stock = population(24)
    rows = screen(trade, stock)
    shortlist = rows.filter("factored")
    print(
        "Drawn / buildable / proof / factored",
        len(rows),
        rows["buildable"].sum(),
        rows["proof"].sum(),
        len(shortlist),
    )
    print(f"First screen {perf_counter() - start:.3f} s")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        rows.write_parquet(args.output / "stock.parquet")
    # Retest the lightest candidate at each stringer count. No promise
    # that other combinations would have the same controlling order.
    leaders = shortlist.unique(subset=["stringers"], keep="first", maintain_order=True)
    for row in leaders.iter_rows(named=True):
        i = row["candidate"]
        print("Stock", i, "stringers", row["stringers"], "ring bays", row["bays"])
        model = trade.design(i)
        service, outside, loss, peak = replay(model.refine(2))
        if (
            loss.lower >= required
            and peak <= limit
            and not loss.modes[0].resolution()[1].needs_review
        ):
            break
    else:
        raise ArithmeticError("All leaders require another design or a finer stability model.")
    print("Stock model for follow-up", i)
    if args.output:
        ts.write_html(
            args.output / "stock.html", service, outside, loss, title=f"Stock {i}", units="SI"
        )
    start = perf_counter()
    relaxed, history = refine(model)
    print(
        "Continuous relaxation", len(history), "evaluations", round(perf_counter() - start, 3), "s"
    )
    print(history.tail(1))
    if args.output:
        history.write_csv(args.output / "iterations.csv")
    replay(relaxed.refine(3))
    print(
        "Retain the stock drawing. Review local response and imperfection sensitivity separately."
    )


if __name__ == "__main__":
    main()
