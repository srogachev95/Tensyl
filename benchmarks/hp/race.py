"""Time the entire adaptive solve, including discarded trials and shape checks."""

import json
from pathlib import Path
from sys import argv
from time import perf_counter

import numpy as np

from tensyl.shells.system.compact import Fit
from tensyl.study.runner import _plain

from . import adapt, cases, field

# Begin with a single interval in the panel. If this changes the shape,
# grade the panel near each bond before increasing degree once more.
EDGES = (0.025, 0.975)
PARTITIONS = (
    adapt.CANDIDATES[0],
    adapt.CANDIDATES[1],
    adapt.CHECKS[0],
    adapt.Mesh(8, (5, 12, 5), EDGES),
    adapt.Mesh(10, (6, 14, 6), EDGES),
)


def prepare(base, method, index, sharp):
    if method == "hp":
        mesh = PARTITIONS[index]
        return field.prepare(
            base, mesh.panel, cuts=mesh.cuts, stock=mesh.stock, sharp=sharp, reflect=True
        ), (0,)
    if method != "enriched":
        raise ValueError("Choose hp or enriched.")
    (land,) = base.assembly.region_map.values()
    order = land.count * (2 + 2 * index)
    seq = range(0, order + 1, land.count)
    return base.fourier(seq, enrichment=Fit(sharp=sharp, reflect=True)), range(order + 1)


def buckle(name, kind, method, elements, index, step):
    start = perf_counter()
    base, load = getattr(cases, name)(elements)
    sharp = kind == "linear" and name == "barrel"
    model, orders = prepare(base, method, index, sharp)
    ready = perf_counter()
    if kind == "linear":
        state = model.solve(load, geometry="linear")
        loaded = perf_counter()
        mode = state.linear_buckling(orders=orders)
        if mode.factor_interval is None:
            raise ArithmeticError("Unresolved linear search.")
        phase = min(mode.families, key=lambda f: f.value).phase
        row = dict(event="linear", factor=mode.factor, interval=mode.factor_interval, phase=phase)
    else:
        path = model.trace(load, step=step, steps=60, stop_after_turns=1, tolerance=1e-8)
        loaded = perf_counter()
        result = path.buckling(orders=orders, cyclic=True, rtol=1e-4)
        if result.factor is None:
            raise ArithmeticError(f"{result.status} at {result.before.factor}")
        (mode,) = result.modes
        state = result.before.solution()
        row = dict(
            event="turn" if result.turn else "bifurcation",
            factor=result.factor,
            phase=mode._space.phase,
            before=result.before.factor,
            after=result.after.factor,
            work=list(result.work[0]),
            rejected=list(path.rejected),
            samples=result.sample_count,
        )
    theta = np.arange(model.repeats * 64) * (2 * np.pi / (model.repeats * 64))
    motion = mode.at(theta)
    row.update(
        elements=elements,
        index=index,
        step=step,
        order=orders[-1],
        sharp=sharp,
        width=model.width,
        angles=len(model.space.theta),
        sectors=model.repeats,
        axial_N=state.case.axial_force,
        pressure_Pa=state.case.pressure,
        support_N=state.reactions[:, 0, 0].tolist(),
        residual=mode.residual,
        equilibrium=mode.equilibrium_residual,
        setup=ready - start,
        preload=loaded - ready,
        seconds=perf_counter() - start,
    )
    return adapt.Trial(row, motion)


def refine(run, path, log):
    """Test adjacent angular spaces at the fine meridian resolution."""
    step = 0.3 if path else 0
    initial = run(24, 0, step)
    for i in range(1, 4):
        coarse = run(48, i, step)
        fine = run(96, i, step)
        change = adapt.compare(coarse, fine)
        log(dict(initial=adapt.compare(initial, coarse), meridian=change))
        if not change["passed"]:
            continue
        richer = run(96, i + 1, step)
        angular = adapt.compare(fine, richer)
        log(dict(angular=angular))
        if not angular["passed"]:
            continue
        if not path:
            return richer
        final = run(96, i + 1, step / 2)
        check = adapt.compare(richer, final)
        log(dict(path_step=check))
        if check["passed"]:
            return final
        raise ArithmeticError("Smaller steps changed the loss.")
    raise ArithmeticError("Angular or meridian budget exhausted.")


def measure(name, kind, method):
    if kind not in ("path", "linear") or name not in ("barrel", "dome"):
        raise ValueError("Choose barrel or dome and path or linear.")
    key = f"{name}-{kind}-{method}"
    records = []
    cache = {}

    def log(row):
        records.append(row)
        print(key, json.dumps(_plain(row), allow_nan=False), flush=True)

    def run(n, i, step):
        if (n, i, step) not in cache:
            trial = buckle(name, kind, method, n, i, step)
            log(trial.record)
            cache[n, i, step] = trial
        return cache[n, i, step]

    start = perf_counter()
    try:
        result = refine(run, kind == "path", log)
        log(dict(total=perf_counter() - start, runs=len(cache), result=result.record))
        return records, result.motion
    except ArithmeticError as error:
        log(dict(total=perf_counter() - start, runs=len(cache), unresolved=str(error)))
        return records, None


def study(root, name, kind, method):
    key = f"{name}-{kind}-{method}"
    if kind == "linear":
        # Populate the compiled kernels before timing the short pencils.
        buckle(name, kind, method, 8, 1, 0)
    runs = []
    for _ in range(3 if kind == "linear" else 1):
        records, motion = measure(name, kind, method)
        if motion is None:
            break
        runs.append((records, motion))
    else:
        records, motion = sorted(runs, key=lambda r: r[0][-1]["total"])[len(runs) // 2]
        records[-1]["timings"] = [r[-1]["total"] for r, _ in runs]
        np.save(root / f"{key}.npy", motion)
    (root / f"{key}.json").write_text(json.dumps(_plain(records), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    output = Path(argv[1])
    output.mkdir(exist_ok=True, parents=True)
    for job in argv[2:]:
        study(output, *job.split("-"))
