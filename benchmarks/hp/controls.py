"""Smooth reference problems and cross-basis comparisons for the adaptive run."""

import json
from pathlib import Path
from sys import argv
from time import perf_counter

import numpy as np

from tensyl.study.runner import _plain

from . import adapt, cases, field, study


def stage(method):
    """Check every signed extreme and charge for the denser recovery."""
    start = perf_counter()
    records = []
    study.service(records.append, method)
    return dict(
        total=perf_counter() - start,
        history=[row for row in records if "elements" in row],
        **records[-1],
    )


def tube(method, n, order, *, length=100):
    start = perf_counter()
    base, load = cases.downcomer(n, length=length)
    if method == "hp":
        state = field.equilibrium(base, load, geometry="linear")
        mode = field.smooth_buckling(state, order, 8)
        if mode.factor_interval is None:
            raise ArithmeticError("Unbounded polynomial search.")
        phase = min(mode.families, key=lambda f: f.value).phase
    elif method == "fourier":
        state = base.solve(load, geometry="linear")
        mode = state.linear_buckling(orders=range(order + 1), tolerance=1e-7)
        if mode.factor is None:
            raise ArithmeticError("Unresolved Fourier control.")
        phase = min(mode.dominant_order % 8, -mode.dominant_order % 8)
    else:
        raise ValueError("Use fourier or hp.")
    if mode.factor is None:
        raise ArithmeticError("Unresolved smooth tube.")
    motion = mode.at(np.arange(256) * (2 * np.pi / 256))
    powers = np.sum(abs(np.fft.rfft(motion, axis=0)) ** 2, axis=(1, 2))
    row = dict(
        method=method,
        length_in=length,
        elements=n,
        order=order,
        phase=phase,
        sectors=8,
        event="linear",
        factor=mode.factor,
        pressure_Pa=load.pressure * mode.factor,
        lobes=int(np.argmax(powers)),
        residual=mode.residual,
        balance=mode.equilibrium_residual,
        seconds=perf_counter() - start,
    )
    return adapt.Trial(row, motion)


def tube_path(method, n, order, step):
    """Check the nonlinear tangent separately on the same smooth cylinder."""
    start = perf_counter()
    base, load = cases.downcomer(n)
    hp = method == "hp"
    model = field.prepare(base, (order,), sectors=8) if hp else base
    path = model.trace(load, step=step, steps=round(1.4 / step), tolerance=1e-9)
    loss = path.buckling(orders=(0,) if hp else range(order + 1), cyclic=hp, rtol=2e-6)
    if loss.factor is None:
        raise ArithmeticError(f"Smooth path {loss.status}.")
    (mode,) = loss.modes
    motion = mode.at(np.arange(256) * (2 * np.pi / 256))
    phase = mode._space.phase if hp else min(mode.order % 8, -mode.order % 8)
    row = dict(
        method=method,
        elements=n,
        order=order,
        phase=phase,
        sectors=8,
        event="turn" if loss.turn else "bifurcation",
        factor=loss.factor,
        pressure_Pa=load.pressure * loss.factor,
        before=loss.before.factor,
        after=loss.after.factor,
        work=loss.work[0],
        seconds=perf_counter() - start,
        step=step,
    )
    return adapt.Trial(row, motion)


def paths():
    rows = []
    for n, step in ((48, 0.2), (96, 0.1)):
        reference = tube_path("fourier", n, 24, step)
        trial = tube_path("hp", n, 8, step)
        rows.append(
            dict(fourier=reference.record, hp=trial.record, cross=adapt.compare(reference, trial))
        )
    return rows


def smooth(root, *, length=100, degrees=(4, 6, 8, 10)):
    """Independent Fourier order sweeps and an angular p sweep on each meridian mesh."""
    rows = []
    previous = {}
    for n in (24, 48, 96, 144):
        mesh = {}
        for method, orders in (("fourier", (8, 16, 24)), ("hp", degrees)):
            last = None
            for p in orders:
                trial = tube(method, n, p, length=length)
                if last:
                    trial.record["angular"] = adapt.compare(last, trial)
                rows.append(trial.record)
                last = trial
            mesh[method] = trial
            if method in previous:
                trial.record["meridian"] = adapt.compare(previous[method], trial)
        mesh["hp"].record["cross"] = adapt.compare(mesh["fourier"], mesh["hp"])
        previous = mesh
    for method, trial in previous.items():
        np.save(root / f"tube-{length}-{method}.npy", trial.motion)
    return rows


def compare(root, name, kind):
    def read(method):
        key = f"{name}-{kind}-{method}"
        report = json.loads((root / f"{key}.json").read_text())[-1]
        if "unresolved" in report:
            raise ArithmeticError(f"{key} {report['unresolved']}")
        trial = adapt.Trial(report["result"], np.load(root / f"{key}.npy"))
        return trial, report["total"], report["runs"]

    hp, a, na = read("hp")
    enriched, b, nb = read("enriched")
    return dict(
        name=name,
        kind=kind,
        hp=hp.record["factor"],
        enriched=enriched.record["factor"],
        hp_seconds=a,
        enriched_seconds=b,
        speedup=b / a,
        hp_trials=na,
        enriched_trials=nb,
        **adapt.compare(enriched, hp),
    )


def write(root, name, value):
    (root / f"{name}.json").write_text(json.dumps(_plain(value), indent=2, allow_nan=False) + "\n")


def controls(root):
    root.mkdir(exist_ok=True, parents=True)
    stage("enriched")
    runs = {m: [] for m in ("hp", "enriched", "explicit")}
    for method in ("hp", "enriched", "explicit", "enriched", "hp", "hp", "enriched"):
        row = stage(method)
        runs[method].append(row)
        print(method, row["total"], row["history"][-1]["elements"])
    for method in ("hp", "explicit"):
        for hp, ref in zip(runs[method][0]["history"], runs["enriched"][0]["history"], strict=True):
            if hp["elements"] != ref["elements"]:
                raise ArithmeticError("Stage refinement chose different meshes.")
            np.testing.assert_allclose(hp["peaks_Pa"], ref["peaks_Pa"], rtol=1e-7)
            np.testing.assert_allclose(hp["reaction_N"], ref["reaction_N"], rtol=1e-7)
    write(root, "stage", runs)
    rows = smooth(root)
    write(root, "smooth", rows)
    print(rows[-1])
    write(root, "short", smooth(root, length=12, degrees=(4, 6, 8, 10, 12, 14)))
    write(root, "tube-path", paths())


if __name__ == "__main__":
    folder = Path(argv[1])
    if len(argv) == 2:
        controls(folder)
    elif argv[2:] == ["compare"]:
        comparisons = [
            compare(folder, case, kind)
            for case in ("barrel", "dome")
            for kind in ("linear", "path")
        ]
        write(folder, "comparison", comparisons)
        for item in comparisons:
            print(item)
    else:
        raise ValueError("Supply the result directory and optionally compare.")
