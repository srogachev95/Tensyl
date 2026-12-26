"""Repeat both real representations on the same 70 drawings, then refine the wide strip."""

from dataclasses import asdict, replace

import numpy as np

from .integration import WIDE, Fit, cases, emit, run
from .verification import verify

PAIRED = Fit(reflect=True)


def compare(case):
    _, full, _ = run(case)
    _, reduced, row = run(case, PAIRED)
    if not (full.factor_interval and reduced.factor_interval):
        raise ArithmeticError("Both searches need a bounded first load.")
    original = {f.phase: f for f in full.families}
    if set(original) != {0, 1, 2, 3} or set(original) != {f.phase for f in reduced.families}:
        raise ArithmeticError("Missing phase.")
    phases = []
    for f in reduced.families:
        b = original[f.phase]
        if f.paired != (f.phase in (1, 2)) or f.coordinates * (1 + f.paired) != b.coordinates:
            raise ArithmeticError("Unexpected phase dimension.")
        phases.append(dict(**asdict(f), full=b.value, difference=abs(f.value / b.value - 1)))
    return dict(**row, phases=phases, full_kip=1000 * full.factor)


def sweep():
    drawings = cases("holdout") + cases("matrix")
    if len(drawings) != 70 or len(set(drawings)) != 70:
        raise ValueError("Check the archived six-land drawings.")
    for case in drawings:
        try:
            emit(**asdict(case), **compare(case))
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            emit(**asdict(case), status="unresolved", diagnostic=str(exc))


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["sweep"]:
        sweep()
    elif sys.argv[1:] == ["wide"]:
        verify(WIDE, fit=PAIRED, splits=4)
        for n in (24, 192, 256, 384):
            case = replace(WIDE, elements=n)
            _, mode, record = run(case, PAIRED)
            emit(**asdict(case), **record, phases=[asdict(f) for f in mode.families])
    else:
        raise SystemExit("Choose sweep or wide.")
