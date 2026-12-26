"""Run the common shell solve against the six-land split calculation.

All section actions use the skin datum. The prescribed axial force is
a balanced pair, so the support residual excludes the applied start load.
Add it back to read the force transmitted by the clamped cut.
"""

import argparse
from dataclasses import asdict
from time import perf_counter

import numpy as np

import tensyl as ts
from benchmarks.orthogrid_cylinders import DIMENSIONS, INCREMENT, land, model
from tensyl.shells.system.compact import Fit

from .peer import SAMPLES, WIDE, cases, fitted
from .space import PERIOD, quadrature
from .study import CHECK, Barrel, Case, emit, solve

COARSE = Fit()


def drawing(case, count=6, angle=0.0):
    base = model(case.design, case.side, elements=case.elements)
    stock = land(
        DIMENSIONS[case.design - 1][0],
        case.side,
        thickness=case.thickness,
        eccentricity=case.eccentricity,
    )
    if case.uniform:
        stock = base.assembly.parts["wall"].wall
    strip = ts.Land(wall=stock, count=count, width=case.width, angle=angle)
    return base.with_regions({"wall": (strip,)})


def run(case, fit=COARSE, order=36):
    start = perf_counter()
    base = drawing(case)
    prepared = base.fourier(range(0, order + 1, 6), enrichment=fit)
    created = perf_counter()
    state = prepared.solve(INCREMENT, geometry="linear")
    loaded = perf_counter()
    mode = state.linear_buckling(orders=range(order + 1))
    searched = perf_counter()
    row = state.pickup("wall", u=0.5).row(0, named=True)
    edge = case.width / (2 * base._mesh.reference[0, 0, 0])
    inside, outside = (
        state.at("wall", u=0.5, theta=edge, region=region) for region in ("land", "acreage")
    )
    metrics = dict(
        status=mode.status,
        kip=None if mode.factor is None else 1000 * mode.factor,
        bound=mode.bound,
        residual=mode.residual,
        balance=mode.equilibrium_residual,
        axial_kip=INCREMENT.axial_force / 1000,
        pressure=INCREMENT.pressure,
        start_kip=(state.reactions[0, 0, 0] - INCREMENT.axial_force) / 1000,
        support_kip=state.reactions[0, 0, 0] / 1000,
        section_kip=(row["land_force"] + row["acreage_force"]) / 1000,
        shortening=-state.displacements[-1, 0],
        pickup=row["pickup"],
        moment_jump=inside.moment[1] - outside.moment[1],
        hoop_jump=inside.membrane_force[1] - outside.membrane_force[1],
        columns=prepared.width,
        points=len(prepared.space.theta),
        prepare_s=created - start,
        preload_s=loaded - created,
        search_s=searched - loaded,
        recover_s=perf_counter() - searched,
    )
    return state, mode, metrics


def match(mode, ref):
    """Project real full-circle radial motion on the reference phase orbit."""
    k = ref.metrics["phase"]
    family = ref.families[k]
    theta, weights = quadrature(SAMPLES, family.barrel.edge, extra=12)
    a = ref.vectors[k][0].reshape(-1, 6, family.width)[:, 2]
    sector = (family.at(theta)[:, 0] @ a.T) * np.sqrt(weights[:, None])
    phase = np.exp(1j * k * PERIOD * np.arange(6))
    orbit = (phase[:, None, None] * sector).ravel()
    full = theta[None, :] + np.arange(6)[:, None] * PERIOD
    radial = (mode.at(full)[..., 1] * np.sqrt(weights[:, None])).ravel()
    # The alternating and periodic families have one real phase each.
    vectors = [orbit.real] if k in (0, 3) else [orbit.real, orbit.imag]
    q, _ = np.linalg.qr(np.column_stack(vectors))
    return float(np.linalg.norm(q.T @ radial) ** 2 / (radial @ radial))


def compare(case):
    record = asdict(case)
    try:
        _, mode, data = run(case)
        record.update(data)
        bar = Barrel(case)
        ref = solve(bar, CHECK)
        trial = solve(bar, fitted(36)[1])
        record.update(
            split_kip=ref.metrics["kip"],
            trial_kip=trial.metrics["kip"],
            split_phase=ref.metrics["phase"],
            split_pickup=ref.metrics["pickup"],
        )
        if mode.factor is not None:
            record.update(
                error_pct=100 * (data["kip"] / ref.metrics["kip"] - 1),
                radial_mac=match(mode, ref),
                trial_mac=match(mode, trial),
            )
    except (ArithmeticError, np.linalg.LinAlgError, RuntimeError, ValueError) as exc:
        record.update(status="unresolved", diagnostic=str(exc))
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=("sweep", "nominal", "uniform"))
    suite = parser.parse_args().suite
    drawings = [Case(), Case("outward"), WIDE]
    if suite == "sweep":
        drawings = cases("holdout") + cases("matrix")
        if len(drawings) != 70 or len(set(drawings)) != 70:
            raise ValueError("Check the archived six-land drawings.")
    elif suite == "uniform":
        drawings = [
            Case(side, d, uniform=True) for side in ("inward", "outward") for d in (1, 2, 3)
        ]
    for case in drawings:
        emit(**compare(case))
