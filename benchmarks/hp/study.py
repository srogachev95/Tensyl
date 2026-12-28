"""Run with uv run --extra solver python -m benchmarks.hp.study target/hp."""

import argparse
import json
from pathlib import Path

import numpy as np

from tensyl import inspection
from tensyl.study.runner import _plain

from . import adapt, cases, field


def strength(state, samples=7):
    """Keep the two signed rib extremes and the worst skin fiber on each part."""
    frame = state.strength(samples_per_element=samples, angles=4)
    rows = []
    for name in state.model.assembly.parts:
        for quantity, extreme in (
            ("von_mises", "max"),
            ("axial_stress", "min"),
            ("axial_stress", "max"),
        ):
            data = frame.filter(part=name, quantity=quantity, extreme=extreme)
            if data.height:
                rows.append(data.sort("value", descending=extreme == "max").row(0, named=True))
    return rows


def service(log):
    """The reference check uses the same wet assembly restricted to its mean."""
    previous = None
    for level in (1, 2, 4, 8, 16, 32):
        base, load = cases.stage(level)
        ref = base.solve(load)
        state = field.prepare(base, (4, 4), cuts=(0.5,)).solve(load)
        rows = strength(state)
        peaks = np.array([r["value"] for r in rows])
        change = None if previous is None else np.max(abs(peaks / previous - 1))
        previous = peaks
        mean = np.max(abs(state.q[:, 0] - ref.q[:, 0]))
        extra = np.max(abs(state.q[:, 1:]))
        if max(mean, extra) > 1e-9:
            raise ArithmeticError("The polynomial stage differs from its axisymmetric solution.")
        log(
            dict(
                elements=level * 60,
                peak_change=change,
                residual=state.residual,
                mean_difference=mean,
                nonconstant=extra,
                peaks_Pa=peaks.tolist(),
                reaction_N=2 * np.pi * state.connection("skirt.start").reaction[0, 0],
                common_pressure_Pa=state.pressure("dome", u=0.5)["total"],
            )
        )
        if level >= 16 and change is not None and change < 0.005:
            dense = strength(state, 13)
            sampling = max(
                abs(r["value"] / q["value"] - 1) for r, q in zip(rows, dense, strict=True)
            )
            log(dict(sampling_change=sampling, extremes=dense))
            if sampling < 0.005:
                return state
    raise ArithmeticError("Stage stress refinement exhausted.")


def mode_view(title, result, mode, phase, load):
    """Show actual angular basis values, including the two members of a paired phase."""
    (view,) = inspection._views(title, result)
    assembly = mode._mesh.assembly
    (part,) = view["parts"]
    part["normal"] = assembly.at(part["name"], u=part["u"]).normal
    (land,) = assembly.parts[part["name"]].regions
    n = land.count
    view["angles"] = n * 64
    inspection._mode_basis(view, mode._space)
    edge = round(64 * mode._space.intervals[0].length / land.period)
    view.update(
        phaseIndex=phase,
        amplification=23,
        initialField="normal",
        yaw=1.17 if n == 10 else 0.54,
        landEdges=[64 * j + b for j in range(n) for b in (0, edge)],
        caption=f"{title} · {load}",
        subtitle=f"{n} lands · relative mode · arbitrary sign and scale",
        discretization=f"Polynomial intervals · phases 0–{n // 2} · {len(part['u']) - 1} elements",
    )
    view["fields"]["normal"] = dict(
        key="normal", label="Surface normal", group="Relative motion", unit="relative"
    )
    return view


def load_label(name, factor):
    if name == "barrel":
        return f"−{factor * cases.KIP / 1000:.3f} MN  ({factor * 1000:,.1f} kip)"
    return f"−{factor:.4f} MPa  ({factor * 1e6 / cases.PSI:.1f} psi)"


def shell_views(name, result, state, competing, log):
    (mode,) = result.modes
    title = name.capitalize()
    path = mode_view(
        f"{title} · nonlinear", result, mode, mode._space.phase, load_label(name, result.factor)
    )
    event = "Limit point" if result.turn else "Bifurcation"
    path["subtitle"] = event + " · " + path["subtitle"]
    linear = state.model.solve(result.increment, geometry="linear").linear_buckling(orders=(0,))
    if linear.factor_interval is None:
        raise ArithmeticError("Unresolved frozen prestress comparison.")
    phase = min(linear.families, key=lambda family: family.value).phase
    log(
        dict(
            linear_interval=linear.factor_interval,
            phase=phase,
            residual=linear.residual,
            equilibrium=linear.equilibrium_residual,
            families=linear.families,
        )
    )
    frozen = mode_view(f"{title} · linear", linear, linear, phase, load_label(name, linear.factor))
    frozen["subtitle"] = "Frozen prestress · " + frozen["subtitle"]
    (equilibrium,) = inspection._views(f"{title} · fields", state, samples=4, angles=40)
    equilibrium.update(
        caption=title + " · last stable sample",
        yaw=path["yaw"],
        discretization=f"Polynomial sector · {state.model.repeats} lands",
    )
    views = [path]
    if competing is not None:
        (other,) = competing.modes
        coarse = mode_view(
            f"{title} · coarse",
            competing,
            other,
            other._space.phase,
            load_label(name, competing.factor),
        )
        coarse["subtitle"] = "Coarser angular mesh · changed phase on refinement · comparison only"
        views.append(coarse)
    views.extend([frozen, equilibrium])
    return views


def export(folder, results, stage, evidence):
    """One self-contained inspector, plus numerical checks independent of the display mesh."""
    views = []
    for name, (result, state, competing) in results.items():
        views.extend(shell_views(name, result, state, competing, evidence[name].append))
    (ascent,) = inspection._views("Stage · ascent", stage, samples=7, angles=1)
    ascent.update(
        caption="Common-dome stage · ascent",
        cutaway=True,
        subtitle="Nonlinear equilibrium · prescribed fill levels · axisymmetric response",
    )
    views.append(ascent)
    inspection._save(folder / "shells.html", "Polynomial shell study", "SI", views, None)
    (folder / "checks.json").write_text(
        json.dumps(_plain(evidence), indent=2, allow_nan=False) + "\n"
    )


def run(folder):
    folder.mkdir(exist_ok=True, parents=True)
    evidence = {name: [] for name in ("barrel", "dome", "stage")}
    results = {}
    for drawing in (cases.barrel, cases.dome):
        name = drawing.__name__
        log = evidence[name].append
        result, state, competing = adapt.solve(drawing, log)
        print(name, result.factor, flush=True)
        results[name] = result, state, competing
    stage = service(evidence["stage"].append)
    export(folder, results, stage, evidence)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    run(parser.parse_args().folder)
