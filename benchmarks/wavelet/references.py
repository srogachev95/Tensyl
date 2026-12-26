"""Challenge the angular reference without changing the meridian or the linear bond."""

from .peer import SAMPLES, cases, fitted
from .study import Barrel, Space, report


def sweep():
    drawings = cases("holdout") + cases("matrix")
    if len(drawings) != 70 or len(set(drawings)) != 70:
        raise ValueError("Check the two development sets.")
    for case in drawings:
        report(
            Barrel(case),
            [
                ("split12", Space("split", degrees=(12, 36)), dict(extra=8)),
                ("wider48", fitted(48)[1], dict(extra=8)),
            ],
            samples=SAMPLES,
        )


if __name__ == "__main__":
    sweep()
