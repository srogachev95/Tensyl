"""Screen the same joined shell with every gallery pattern. All quantities are SI."""

import argparse
import runpy
from pathlib import Path

import polars as pl

import tensyl as ts
from tensyl import study


def compare():
    """Use a common pressure envelope and mesh, with no requirement for shared rib labels."""
    gallery = runpy.run_path(str(Path(__file__).with_name("pattern_gallery.py")))
    patterns = gallery["build_patterns"]()
    tank = study.prepare(study.parse(study.example("tank")))
    catalog = ts.SectionSweep([ts.prepare(p.cell) for p in patterns])
    variants = tank.base.designs({"barrel": catalog})
    probes = {
        "hoop": ts.Probe("barrel", "N22", u=0.5),
        "skin": ts.Peak("barrel", "von_mises"),
        "rib": ts.Peak("barrel", "axial_stress"),
    }
    table = variants.solve(tank.cases.values(), probes=probes, orders=range(81), size=16)
    labels = pl.DataFrame(
        {"candidate": range(len(patterns)), "pattern": [p.slug for p in patterns]}
    )
    table = labels.join(table, on="candidate", validate="1:m").sort("candidate", "case")
    return table, variants, tank.cases, probes


def drawing(index, variants, cases, probes, name):
    return study.capture(
        variants.design(index),
        id=name,
        units="SI",
        cases=cases.values(),
        probes=probes,
        jobs={
            "service": dict(kind="solve", case="fill", strength=True, stability={"through": 80}),
            "vacuum": dict(
                kind="buckling",
                increment="external",
                orders={"through": 120},
                max_factor=2.0,
                tolerance=1e-8,
            ),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Save the full table and one standalone study.")
    parser.add_argument(
        "--pattern", default="kagome", help="Gallery slug for the standalone study."
    )
    args = parser.parse_args()
    table, variants, cases, probes = compare()
    with pl.Config(tbl_rows=40):
        print(
            table.select(
                "pattern", "case", "mass", "rib", "rib.member", "orders_positive", "diagnostic"
            )
        )
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        table.write_parquet(args.output / "patterns.parquet")
        selected = table.filter(pattern=args.pattern)
        if selected.is_empty():
            parser.error("Choose one of " + ", ".join(table["pattern"].unique().sort()))
        spec = drawing(selected["candidate"][0], variants, cases, probes, args.pattern)
        file = args.output / (args.pattern + ".yaml")
        file.write_text(spec.yaml(), encoding="utf-8")
        analysis = study.run(study.read(file))
        if analysis.report["status"] != "computed":
            raise ArithmeticError(analysis.json())
        analysis.write_html(file.with_suffix(".html"))
