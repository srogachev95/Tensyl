"""Reproduce the basis comparisons in the Fourier and wavelet design review.

The fitted functions are scaling functions. No child details are active.
Keep one-sided in-plane slopes in the last two columns of each family.
"""

import argparse

import numpy as np

from .cluster import overlap
from .review import key, rows
from .space import Fitted, quadrature
from .study import CHECK, Barrel, Case, Space, emit, report, solve

WIDE = Case("outward", 2, 8.0, 0.18, 1.0)
SAMPLES = Fitted("sharp", 96, degrees=(8, 20), reach=0.25)


def cases(suite):
    return [Case(*key(r)) for r in rows(suite) if r["name"] == "split10" and not r["uniform"]]


def fitted(n, p=6, q=7, reach=0.25):
    trial = Fitted("sharp", n, degrees=(p, q), project=True, reach=reach)
    return f"F{n}L{p}P{q}R{reach}", trial, {}


def edges():
    edge, land = (2, 0, 0), (0, 0, 0)
    groups = {"": (), "Edge": (edge,), "Land": (land,), "Both": (edge, land)}
    for case in cases("holdout"):
        specs = [("split8", Space("split"), {})]
        for name, cells in groups.items():
            specs.append((f"sharp{name}36", Space("sharp", 36, cells, project=True), {}))
        report(Barrel(case), specs)


def land():
    report(
        Barrel(WIDE),
        [
            (f"land{p}F{n}", Fitted("sharp", n, degrees=(p, 20), project=True), dict(extra=8))
            for n in (24, 36, 48)
            for p in (6, 8, 10, 12)
        ],
        track_mode=True,
    )


def reach():
    specs = [fitted(n, 6, q, r) for n in (24, 36) for r in (0.125, 0.25, 0.5) for q in (5, 7)]
    specs.extend(fitted(n, 6, q, -1) for n in (6, 12, 24) for q in (10, 14, 18))
    report(Barrel(WIDE), specs)


def compare(case):
    report(
        Barrel(case),
        [fitted(24), fitted(36), ("split8", Space("split"), {})],
        samples=SAMPLES,
    )


def sweep():
    drawings = cases("holdout") + cases("matrix")
    if len(drawings) != 70 or len(set(drawings)) != 70:
        raise ValueError("Check the two archived sets of landed drawings.")
    for case in drawings:
        compare(case)


def refine():
    for elements in (48, 96, 192):
        compare(Case("outward", 2, 8.0, 0.18, 1.0, elements))
    report(
        Barrel(Case("outward", 2, 8.0, 0.18, 1.0, 256)),
        [fitted(36), ("split12", Space("split", degrees=(12, 36)), {})],
        samples=SAMPLES,
    )


def radial(state, k, theta, weights):
    a = state.vectors[k].reshape(3, -1, 6, state.families[k].width)[:, :, 2]
    v = (a @ state.families[k].at(theta)[:, 0].T) * np.sqrt(weights)
    return v.reshape(3, -1).T


def clusters():
    for case in (
        Case("outward", 1, 8.0, 0.18, 1.0),
        Case("inward", 2, 8.0, 0.18, 1.0),
        WIDE,
        Case("outward", 2),
    ):
        bar = Barrel(case)
        theta, w = quadrature(SAMPLES, bar.edge, extra=12)
        ref = solve(bar, CHECK, count=3)
        for n in (24, 36):
            state = solve(bar, fitted(n)[1], count=3)
            for k in range(4):
                a = radial(state, k, theta, w)
                b = radial(ref, k, theta, w)
                emit(
                    design=case.design,
                    side=case.side,
                    width=case.width,
                    n=n,
                    k=k,
                    ref=(ref.loads[k] * 1000).tolist(),
                    kip=(state.loads[k] * 1000).tolist(),
                    mac=overlap(a, b)[0],
                    pair=overlap(a[:, :2], b[:, :2])[1],
                )


if __name__ == "__main__":
    suites = {f.__name__: f for f in (edges, land, reach, sweep, refine, clusters)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=suites)
    suites[parser.parse_args().suite]()
