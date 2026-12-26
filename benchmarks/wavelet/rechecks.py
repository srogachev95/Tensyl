"""Repeat the missed force checks and challenge the unresolved narrow strip."""

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

from tensyl import Accuracy
from tensyl.shells.analysis.linear_check import check

from .integration import COARSE, INCREMENT, WIDE, drawing, run
from .local import graded, local_solve
from .peer import SAMPLES, fitted
from .study import Barrel, Case, Space, emit, report


def refine(path):
    with path.open() as stream:
        rows = [json.loads(s) for s in stream]
    if len(rows) != 70 or any(r.get("section_kip") is None for r in rows):
        raise ValueError("Supply the full 70-drawing force sweep.")
    for row in rows:
        if abs(row["section_kip"] + 1000) > 0.001:
            case = Case(**{k: row[k] for k in asdict(Case())})
            finer = replace(case, elements=2 * case.elements)
            emit(**asdict(finer), **run(finer)[2])
    wide = replace(WIDE, elements=96)
    emit(**asdict(wide), **run(wide)[2])


NARROW = Case("inward", 3, 0.75, 0.36, 0.2)


def narrow():
    specs = [
        (f"split{p}_{q}_{n}", Space("split", degrees=(p, q)), dict(extra=n))
        for p, q, n in [
            (10, 28, 12),
            (10, 36, 12),
            (12, 36, 0),
            (12, 36, 8),
            (12, 36, 16),
            (14, 40, 12),
        ]
    ]
    report(Barrel(NARROW), [*specs, fitted(48), fitted(60)], samples=SAMPLES)


def circle():
    for n, levels in [(48, 0), (48, 1), (96, 1), (144, 2), (192, 2)]:
        row = dict(**asdict(NARROW), n=n, levels=levels)
        try:
            row.update(local_solve(graded(NARROW, n, levels)))
        except (ValueError, ArithmeticError, RuntimeError) as exc:
            row.update(status="unresolved", diagnostic=str(exc))
        emit(**row)


def sections():
    for side in ("inward", "outward"):
        for design in (1, 2, 3):
            case = Case(side, design, uniform=True, elements=48)
            emit(**asdict(case), **run(case)[2])
    wide = replace(WIDE, elements=192)
    emit(**asdict(wide), **run(wide)[2])


def budget():
    case = replace(WIDE, elements=384)
    result = check(
        drawing(case),
        INCREMENT,
        accuracy=Accuracy(max_order=36, guard=1),
        start=36,
        max_splits=0,
        max_solves=1,
        fit=COARSE,
    )
    emit(**asdict(case), **asdict(result), factor=result.factor)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=("refine", "narrow", "budget", "sections", "circle"))
    parser.add_argument(
        "--sweep", type=Path, default=Path(__file__).parent / "results/common/common.jsonl"
    )
    args = parser.parse_args()
    if args.suite == "refine":
        refine(args.sweep)
    elif args.suite == "narrow":
        narrow()
    elif args.suite == "sections":
        sections()
    elif args.suite == "circle":
        circle()
    else:
        budget()
