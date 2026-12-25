"""Successive comparisons on nested angular spaces."""

from collections.abc import Callable, Iterable

from tensyl.shells.results.evidence import Evidence


def refine[Window, Sample](
    windows: Iterable[Window],
    solve: Callable[[Window, Sample | None, int], Sample | None],
    compare: Callable[[Window, Sample, Evidence | None], Evidence],
    *,
    stop: Callable[[Evidence], bool] | None = None,
) -> tuple[Sample, list[Evidence]]:
    """Keep the last successful sample and the evidence for each comparison.

    A solve may return None after recording a failed enlargement. Never
    record an unsuccessful attempt as another level of convergence.
    """
    history: list[Evidence] = []
    current = None
    for index, window in enumerate(windows):
        sample = solve(window, current, index)
        if sample is None:
            break
        row = compare(window, sample, history[-1] if history else None)
        history.append(row)
        current = sample
        if stop is not None and stop(row):
            break
    if current is None:
        raise ValueError("Choose at least one successful refinement window.")
    return current, history
