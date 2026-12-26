"""Count negative directions in a real symmetric lower band by congruence.

A block as wide as the lower bandwidth couples only to the next block.
Diagonalize the current Schur complement before eliminating it. A small
pivot in a leading block can occur even when the complete matrix is
regular. In that case decline the count and choose another shift.
"""

import numpy as np
from scipy.linalg import eigh


def negative_count(band, scale):
    """Scale by an elastic diagonal or by the diagonal blocks of a matching band.

    With the full elastic band, each block eigenbasis V satisfies
    V.T K_local V = I. Then V diag(1/lambda) V.T still inverts the
    Schur block, so the coupling update and pivot test are unchanged.
    """
    a = np.asarray(band)
    scale = np.asarray(scale)
    metric = None
    if a.ndim == 2 and scale.shape == a.shape and scale.size:
        if np.iscomplexobj(scale) or not np.isfinite(scale).all():
            raise ValueError("Use a finite real elastic band.")
        metric, scale = scale, scale[0]
    if a.ndim != 2 or not a.size or scale.shape != (a.shape[1],):
        raise ValueError("Use a lower band and one elastic diagonal per column.")
    if np.iscomplexobj(a) or not np.all(np.isfinite(a)):
        raise ValueError("Use a finite real symmetric band.")
    if not np.all(np.isfinite(scale) & (scale > 0)):
        raise ArithmeticError("A positive elastic scale is required.")
    d = 1 / np.sqrt(scale)
    size = len(d)
    block = max(1, len(a) - 1)
    update = 0.0
    count = 0
    for first in range(0, size, block):
        stop = min(first + block, size)
        columns = np.arange(first, stop)
        gap = abs(columns[:, None] - columns)
        index = (gap, np.minimum(columns[:, None], columns))
        diag = d[columns, None] * a[index] * d[columns] - update
        if metric is None:
            values, vectors = eigh(diag, driver="evd")
        else:
            local = d[columns, None] * metric[index] * d[columns]
            values, vectors = eigh(diag, local, driver="gvd")
        pivot = np.min(abs(values))
        if pivot <= 1e-10 * max(1.0, np.max(abs(values))):
            raise ArithmeticError("Indeterminate inertia at this shift. Move into a clear gap.")
        count += int(np.count_nonzero(values < 0))
        if stop == size or len(a) == 1:
            continue
        rows = np.arange(stop, min(stop + block, size))[:, None]
        gap = rows - columns
        off = np.where(gap <= block, a[np.minimum(gap, block), columns], 0.0)
        coupling = (d[rows] * off * d[columns]) @ vectors
        update = (coupling / values) @ coupling.T
    return count
