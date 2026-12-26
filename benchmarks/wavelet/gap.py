"""Count both sides of the first mode exchange on the wide six-land cylinders."""

from dataclasses import replace

import numpy as np

from tensyl.shells.solve.inertia import negative_count

from .cluster import overlap
from .peer import SAMPLES, WIDE, fitted, radial
from .space import quadrature
from .study import CHECK, Barrel, Case, Space, emit, solve

# Fixed gaps chosen from the archived three-mode spectra before counting.
# A conjugate pair represents two real modes over the complete shell.
MULTIPLICITY = (1, 2, 2, 1)


def count(state, gap, *, blocks=False):
    base = state.families[0]
    stress = base.barrel.stress(state.q, base.phi, base.theta)
    result = []
    for family in state.families:
        K = family.K
        G = family.geometric(stress)
        result.append(negative_count(K + (gap / 1000) * G, K if blocks else K[0]))
    return result


def audit(case, gap):
    bar = Barrel(case)
    theta, w = quadrature(SAMPLES, bar.edge, extra=12)
    baseline = Space("split", degrees=(12, 36)) if case.elements == 256 else CHECK
    ref = solve(bar, baseline, count=3)
    fit = solve(bar, fitted(36)[1], count=3)
    counts = [count(s, gap) for s in (ref, fit)]
    if counts[0] != counts[1]:
        raise ArithmeticError(f"Unequal counts below {gap} kip: {counts}")
    matches = []
    for k, n in enumerate(counts[0]):
        if not n:
            continue
        if n >= 3:
            raise ArithmeticError("Extend the search beyond the cluster.")
        for s in (ref, fit):
            if not s.loads[k, n - 1] * 1000 < gap < s.loads[k, n] * 1000:
                raise ArithmeticError("Spectrum disagrees with inertia.")
        a, b = (radial(s, k, theta, w)[:, :n] for s in (ref, fit))
        if min(np.linalg.matrix_rank(a), np.linalg.matrix_rank(b)) != n:
            raise ArithmeticError("Incomplete radial cluster.")
        matches.append(overlap(a, b)[1])
    return dict(
        degrees=baseline.degrees,
        gap_kip=gap,
        counts=counts,
        multiplicity=sum(np.multiply(MULTIPLICITY, counts[0])),
        min_squared_cosine=min(matches),
        split_kip=(ref.loads * 1000).tolist(),
        fit_kip=(fit.loads * 1000).tolist(),
    )


if __name__ == "__main__":
    for case, gap in [
        (Case("outward", 1, 8.0, 0.18, 1.0), 2338.0),
        (Case("inward", 2, 8.0, 0.18, 1.0), 4260.0),
        (WIDE, 3870.0),
        (replace(WIDE, elements=192), 3800.0),
        (replace(WIDE, elements=256), 3800.0),
    ]:
        record = dict(side=case.side, design=case.design, elements=case.elements)
        try:
            emit(**record, **audit(case, gap))
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            emit(**record, gap_kip=gap, status="unresolved", diagnostic=str(exc))
