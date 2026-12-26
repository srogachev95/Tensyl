"""Compare common cylinder modes with the same split reference and the same load gap."""

from dataclasses import asdict, replace

import numpy as np

from tensyl.shells.analysis.cluster import at_load

from .cluster import overlap
from .gap import MULTIPLICITY, count
from .integration import INCREMENT, drawing
from .peer import SAMPLES, WIDE, cases, radial
from .space import PERIOD, quadrature
from .study import CHECK, Barrel, Case, Space, emit, solve
from .symmetry import PAIRED

GAPS = {
    Case("outward", 1, 8.0, 0.18, 1.0): 2338.0,
    Case("inward", 2, 8.0, 0.18, 1.0): 4260.0,
    WIDE: 3870.0,
    replace(WIDE, elements=192): 3800.0,
    replace(WIDE, elements=256): 3800.0,
}


def samples(group, theta, w):
    # Reconstruct the complex sector orbit from two real samples. The
    # quadrature phase convention is f*cos(k*a) + g*sin(k*a).
    q = group.amplitudes[:-1, 2::6, :]
    f = group.space.at(theta)[:, 0]
    k = group.space.phase
    if group.copies == 2:
        angle = PERIOD * k
        g = (group.space.at(theta + PERIOD)[:, 0] - np.cos(angle) * f) / np.sin(angle)
        f = f - 1j * g
    return ((q @ f.T) * np.sqrt(w)).reshape(len(q), -1).T


def gap_above_first(loads):
    # Include any neighbor whose +/-0.1% load window overlaps the first
    # group. A reference without a separated witness needs more modes.
    ordered = np.sort(loads.ravel())
    for a, b in zip(ordered[:-1], ordered[1:], strict=True):
        if a * 1.001 < b * 0.999:
            return 500 * (a + b)
    raise ArithmeticError("No separated reference load.")


def audit(case, fit=PAIRED, order=36):
    bar = Barrel(case)
    baseline = Space("split", degrees=(12, 36)) if case.elements >= 256 else CHECK
    ref = solve(bar, baseline, count=3)
    gap = GAPS[case] if case in GAPS else gap_above_first(ref.loads)
    scaling = "diagonal"
    try:
        counts = count(ref, gap)
    except ArithmeticError:
        scaling = "elastic_blocks"
        counts = count(ref, gap, blocks=True)
    if max(counts) >= 3:
        raise ArithmeticError("Extend the split reference beyond the group.")
    model = drawing(case).fourier(range(0, order + 1, 6), enrichment=fit)
    state = model.solve(INCREMENT, geometry="linear")
    groups = at_load(state, range(order + 1), gap / 1000, extract=True)
    theta, w = quadrature(SAMPLES, bar.edge, extra=12)
    matches, phases = [], []
    for k, n in enumerate(counts):
        g = groups[k]
        if np.sum(ref.loads[k] * 1000 < gap) != n or g.count != MULTIPLICITY[k] * n:
            raise ArithmeticError(
                f"Phase {k} has {g.count} real modes, split has {MULTIPLICITY[k] * n}."
            )
        if n:
            a, b = radial(ref, k, theta, w)[:, :n], samples(g, theta, w)
            if min(np.linalg.matrix_rank(a), np.linalg.matrix_rank(b)) != n:
                raise ArithmeticError("Incomplete radial group.")
            matches.append(overlap(a, b)[1])
        s = g.spectrum
        phases.append(
            dict(
                phase=k,
                real=g.count,
                kip=(-1000 / s.values).tolist(),
                bound=s.bound,
                residual=max(s.residuals),
                error=max(s.errors),
            )
        )
    return dict(
        degrees=baseline.degrees,
        scaling=scaling,
        gap_kip=gap,
        split_counts=counts,
        split_kip=(1000 * ref.loads).tolist(),
        phases=phases,
        multiplicity=sum(g.count for g in groups.values()),
        min_squared_cosine=min(matches),
    )


def gauges():
    for elements in (24, 96):
        for gauge in (0.300, 0.325):
            case = Case(thickness=gauge, elements=elements)
            model = drawing(case).fourier(range(0, 37, 6), enrichment=PAIRED)
            state = model.solve(INCREMENT, geometry="linear")
            counts = at_load(state, range(37), 2.680)
            emit(**asdict(case), kip=2680, real_counts=counts)


def compare(drawings):

    for case in drawings:
        try:
            emit(**asdict(case), **audit(case))
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            emit(**asdict(case), status="unresolved", diagnostic=str(exc))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=("gauges", "sweep", "wide"))
    suite = parser.parse_args().suite
    if suite == "gauges":
        gauges()
    else:
        compare(cases("holdout") + cases("matrix") if suite == "sweep" else GAPS)
