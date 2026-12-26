"""Repeat angular and meridian checks independently on the two candidate gauges."""

from tensyl import Accuracy, Probe
from tensyl.shells.analysis.linear_check import check

from .integration import COARSE, INCREMENT, WIDE, Case, drawing, emit


def verify(case, *, fit=COARSE, splits=None):
    if splits is None:
        splits = 3 if case == WIDE else 2
    base = drawing(case)
    comparison = check(
        base,
        INCREMENT,
        start=24,
        fit=fit,
        max_splits=splits,
        max_solves=3 * (splits + 1),
        accuracy=Accuracy(max_order=36, stability=0.001, output=0.005, guard=1),
        probes={
            "land": Probe("wall", "N11", u=0.5, theta=0.0, region="land"),
            "panel": Probe("wall", "N11", u=0.5, theta=0.4, region="acreage"),
        },
    )
    emit(
        side=case.side,
        design=case.design,
        gauge=case.thickness,
        status=comparison.reason,
        next_mesh=comparison.next_mesh,
        factor=comparison.factor,
        history=comparison.history,
    )


if __name__ == "__main__":
    for sample in (Case(thickness=0.3), Case(), WIDE):
        verify(sample)
