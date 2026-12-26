"""Measure the effect of the angular space with the meridian and mechanics held fixed.

Run from the project root with python -m benchmarks.wavelet.study and a suite name.
Every row represents a complete equilibrium and four buckling searches, or a recorded
failure. The speed study excludes reference comparisons and drawing preparation.
"""

import argparse
import json
import os
import platform
import sys
from dataclasses import asdict, replace
from importlib.metadata import version
from statistics import median
from time import perf_counter

import numpy as np

from .adapt import adapt, solve
from .pencil import Barrel, Case
from .space import Space, quadrature

SIDES = ("inward", "outward")
GAUGES = (0.2, 0.25, 0.3, 0.325, 0.35, 0.4)
# The first edge pair selected on the nominal outward case. The same
# supports are used on every drawing, scaled by its land width.
EDGE = Space("hybrid", 24, ((2, 0, 0),))
CHECK = Space("split", degrees=(10, 28))
METHODS = {
    "plain24": Space("plain"),
    "plain48": Space("plain", 48),
    "fixed24": Space(),
    "fixed36": Space("fixed", 36),
    "fixed48": Space("fixed", 48),
    "sharp48": Space("sharp", 48),
    "split8": Space("split"),
    "edge": EDGE,
    "wave": Space("wave"),
    "hybrid": Space("hybrid"),
}


def drawings():
    """Include both gauge curves and the full earlier width/offset sweep."""
    for side in SIDES:
        for t in GAUGES:
            yield Case(side, thickness=t)
        for d in (2, 3):
            yield Case(side, d)
        for d in (1, 2, 3):
            yield Case(side, d, uniform=True)
    for d in (1, 2, 3):
        for width in (1.0, 6.0):
            for t in (0.15, 0.2, 0.325, 0.4):
                yield Case(design=d, width=width, thickness=t)
        for e in (0.5, 1.0):
            yield Case(design=d, eccentricity=e)


def compare(state, ref, *, samples=None):
    """Sample the same physical angles for both answers.

    Compare midspan forces in L2 and radial modes at the meridian nodes.
    Distinct phases are orthogonal on a full cylinder.
    """
    case = ref.families[0].barrel
    if samples is None:
        samples = replace(EDGE, order=96, cells=state.space.cells)
    theta, w = quadrature(samples, case.edge, extra=12)

    def field(s):
        phi = s.families[0].at(theta)
        return case.stress(s.q, phi, theta, True)[0, 0]

    def radial(s):
        k = s.metrics["phase"]
        a = s.vectors[k][0].reshape(case.ne + 1, 6, -1)[:, 2]
        return (a @ s.families[k].at(theta)[:, 0].T) * np.sqrt(w)

    a, b = field(state), field(ref)
    rel = np.sqrt(((a - b) ** 2 @ w) / np.maximum(b**2 @ w, 1.0e-24))
    mac = 0.0
    if state.metrics["phase"] == ref.metrics["phase"]:
        u, v = radial(state), radial(ref)
        mac = abs(np.vdot(u, v)) ** 2 / (np.vdot(u, u).real * np.vdot(v, v).real)
    return dict(
        error_pct=100 * (state.metrics["kip"] / ref.metrics["kip"] - 1),
        radial_mac=mac,
        n11_rel=rel[0],
        m22_rel=rel[4],
    )


def runs(bar, name, space, **kw):
    if name in {"wave", "hybrid", "deep", "grow", "held", "pair", "low"}:
        yield from adapt(bar, space, relax=name != "held", grow=name in {"grow", "low"}, **kw)
    else:
        yield solve(bar, space, **kw)


def emit(**row):
    print(json.dumps(row, allow_nan=False, default=float, separators=(",", ":")), flush=True)


def localization(state):
    """Fraction of the first mode's sampled radial norm on the six lands."""
    k = state.metrics["phase"]
    f = state.families[k]
    radial = state.vectors[k][0].reshape(-1, 6, f.width)[:, 2] @ f.phi[:, 0].T
    square = (abs(radial) ** 2).sum(axis=0)
    return (f.regions[0, 1] @ square) / (f.weights @ square)


def report(bar, specs, *, track_mode=False, samples=None):
    case = asdict(bar.case)
    ref = None
    for name, space, options in [("split10", CHECK, {}), *specs]:
        try:
            for state in runs(bar, name, space, **options):
                if name == "split10":
                    ref = state
                diff = compare(state, ref, samples=samples) if ref is not None else {}
                if track_mode:
                    diff["land_radial_fraction"] = localization(state)
                emit(
                    **case,
                    name=name,
                    **asdict(state.space),
                    **options,
                    **{k: v for k, v in state.metrics.items() if k != "cells"},
                    **diff,
                )
        except (ArithmeticError, np.linalg.LinAlgError, RuntimeError, ValueError) as exc:
            emit(
                **case,
                name=name,
                **asdict(space),
                **options,
                status="unresolved",
                diagnostic=str(exc),
            )


def matrix():
    for case in drawings():
        specs = []
        for name, space in METHODS.items():
            if case.uniform and name not in ("plain24", "fixed24", "edge", "split8", "hybrid"):
                continue
            if name == "wave" and (case.design != 1 or case.width != 4 or case.eccentricity):
                continue
            opts = {"passes": 3} if name == "hybrid" else {}
            specs.append((name, space, opts))
        report(Barrel(case), specs)


def push():
    for side in SIDES:
        bar = Barrel(Case(side))
        specs = [
            (f"{kind}{n}", Space(kind, n), {})
            for kind in ("plain", "fixed", "sharp")
            for n in (12, 18, 24, 30, 36, 48, 72, 96)
        ]
        specs.extend(
            [
                ("split6", Space("split", degrees=(6, 14)), {}),
                ("split12", Space("split", degrees=(12, 36)), {}),
                ("split14", Space("split", degrees=(14, 44)), {}),
                ("tight", replace(EDGE, rounding=0.0005), {}),
                ("wide", replace(EDGE, rounding=0.008), {}),
                ("edge", EDGE, {}),
                ("quad", EDGE, dict(extra=16)),
                ("quad_split", CHECK, dict(extra=16)),
                ("held", Space("wave"), dict(passes=5)),
                ("low", Space("hybrid", 12), dict(passes=5)),
                ("pair", Space("hybrid"), dict(passes=4, count=2)),
                ("grow", Space("hybrid"), dict(passes=5)),
                ("deep", Space("hybrid"), dict(passes=7)),
                ("wave", Space("wave"), dict(passes=9)),
            ]
        )
        report(bar, specs)
        for ne in (12, 48, 72):
            report(
                Barrel(Case(side, elements=ne)),
                [
                    ("fixed24", Space(), {}),
                    ("fixed48", Space("fixed", 48), {}),
                    ("edge", EDGE, {}),
                    ("split8", Space("split"), {}),
                    ("hybrid", Space("hybrid"), dict(passes=3)),
                ],
            )


def audit():
    """Retest the high Fourier cutoff and the cases where a phase or mode changed."""
    for case in drawings():
        if case.uniform:
            continue
        specs = [
            ("split6", Space("split", degrees=(6, 14)), {}),
            ("two", EDGE.add([(0, 0, 0)]), {}),
            ("fixed96", Space("fixed", 96, project=True), {}),
        ]
        if case in (Case(), Case("outward")):
            specs.extend(
                [
                    ("sharp96", Space("sharp", 96, project=True), {}),
                    ("quad96", Space("fixed", 96, project=True), dict(extra=16)),
                    ("fixed144", Space("fixed", 144, project=True), {}),
                    ("fixed192", Space("fixed", 192, project=True), {}),
                ]
            )
        if case in (
            Case("outward", 2),
            Case("outward", 3),
            Case(design=3, width=6),
            Case(design=3, width=6, thickness=0.15),
            Case(design=3, width=6, thickness=0.4),
            Case(design=3, width=1, thickness=0.4),
        ):
            specs.extend(
                [
                    ("split14", Space("split", degrees=(14, 44)), {}),
                    ("fixed144", Space("fixed", 144, project=True), {}),
                    ("deep", Space("hybrid"), dict(passes=7)),
                    ("grow", Space("hybrid", project=True), dict(passes=7)),
                ]
            )
        report(Barrel(case), specs)


def choices():
    """Give the next six harmonics the same chance as each compact detail."""
    for case in drawings():
        if case.uniform:
            continue
        specs = [("grow", Space("hybrid", project=True), dict(passes=3))]
        if case == Case(design=3, width=1, thickness=0.4):
            specs.extend(
                [
                    ("split12", Space("split", degrees=(12, 36)), {}),
                    ("quad14", Space("split", degrees=(14, 44)), dict(extra=16)),
                    ("panel44", Space("split", degrees=(10, 44)), {}),
                ]
            )
        report(Barrel(case), specs)


def reuse():
    """Freeze the nominal choice across drawings, then let the selector keep going."""
    for case in drawings():
        if case.uniform:
            continue
        report(
            Barrel(case),
            [
                ("edge30", replace(EDGE, order=30), {}),
                ("edge36", replace(EDGE, order=36), {}),
                ("grow", Space("hybrid", project=True), dict(passes=5)),
            ],
        )


def holdout():
    """Frozen after inspecting the first 46 drawings. These are synthetic variants."""
    stocks = ((2.5, 0.275, 0.25), (5.5, 0.225, 0.75), (0.75, 0.36, 0.2), (8.0, 0.18, 1.0))
    for design in (1, 2, 3):
        for side in SIDES:
            for width, t, e in stocks:
                report(
                    Barrel(Case(side, design, width, t, e)),
                    [
                        ("fixed48", Space("fixed", 48), {}),
                        ("edge36", replace(EDGE, order=36), {}),
                        ("grow", Space("hybrid", project=True), dict(passes=4)),
                        ("split6", Space("split", degrees=(6, 14)), {}),
                        ("fixed96", Space("fixed", 96, project=True), {}),
                    ],
                )


def wide():
    """Recheck near-tied phases and localized modes on the wide thin stock."""
    for side, design in (("outward", 2), ("inward", 2), ("outward", 1)):
        for ne in (24, 48, 72):
            bar = Barrel(Case(side, design, 8.0, 0.18, 1.0, ne))
            specs = [
                ("split8", Space("split"), {}),
                ("split12", Space("split", degrees=(12, 36)), {}),
                ("split14", Space("split", degrees=(14, 44)), {}),
                ("grow", Space("hybrid", project=True), dict(passes=8 if ne == 24 else 5)),
            ]
            if ne == 24:
                specs.extend(
                    [
                        ("split16", Space("split", degrees=(16, 52)), {}),
                        ("fixed144", Space("fixed", 144, project=True), {}),
                        ("fixed192", Space("fixed", 192, project=True), {}),
                        ("quarter", Space("fixed", 96, project=True, rounding=0.0005), {}),
                        ("sharp96", Space("sharp", 96, project=True), {}),
                    ]
                )
            report(bar, specs, track_mode=True)


def axial():
    """Separate meridian error from the error in the wide-land angular space."""
    for ne in (96, 144, 192):
        report(
            Barrel(Case("outward", 2, 8.0, 0.18, 1.0, ne)),
            [("split8", Space("split"), {})],
            track_mode=True,
        )


def timed(bar, name, space):
    start = perf_counter()
    result = None
    options = {"passes": 3} if name in {"hybrid", "grow"} else {}
    if name == "grow5":
        name, options = "grow", {"passes": 5}
    for state in runs(bar, name, space, **options):
        result = state.metrics
    elapsed = perf_counter() - start
    return elapsed, result


def speed(methods=METHODS):
    emit(
        platform=platform.platform(),
        python=sys.version.split()[0],
        libraries={k: version(k) for k in ("numpy", "scipy", "numba", "jax")},
        threads={
            var: os.environ.get(var)
            for var in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS")
        },
    )
    for side in SIDES:
        bar = Barrel(Case(side))
        times = {name: [] for name in methods}
        readings = {}
        for i in range(6):
            # Warm each path once. Rotate the order across measured repeats.
            names = list(methods)
            for name in names[i:] + names[:i]:
                seconds, m = timed(bar, name, methods[name])
                times[name].append(seconds)
                if i and abs(readings[name]["kip"] - m["kip"]) > 1e-5:
                    raise ArithmeticError("Load changed on repetition.")
                readings[name] = m
        for name, ts in times.items():
            emit(
                side=side,
                name=name,
                first_s=ts[0],
                warm_s=ts[1:],
                median_s=median(ts[1:]),
                **readings[name],
            )


def repeat():
    speed(
        {
            "fixed24": Space(),
            "fixed48": Space("fixed", 48),
            "two": EDGE.add([(0, 0, 0)]),
            "edge30": replace(EDGE, order=30),
            "edge36": replace(EDGE, order=36),
            "grow": Space("hybrid", project=True),
            "grow5": Space("hybrid", project=True),
            "split6": Space("split", degrees=(6, 14)),
            "fixed96": Space("fixed", 96, project=True),
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    suites = {
        f.__name__: f
        for f in (matrix, push, speed, audit, choices, reuse, holdout, wide, axial, repeat)
    }
    parser.add_argument("suite", choices=suites)
    suites[parser.parse_args().suite]()
