"""Choose a panel partition by comparing independent displacement and load changes."""

from dataclasses import asdict, dataclass

import numpy as np

from .field import prepare


@dataclass(frozen=True)
class Mesh:
    stock: int
    panel: tuple[int, ...]
    cuts: tuple[float, ...] = ()


# Use the same trial list for both shells. Splits are fractions of clear panel width.
EDGES = (0.125, 0.875)
CANDIDATES = (Mesh(4, (6,)), Mesh(6, (10,)), Mesh(6, (6, 6, 6), EDGES))
CHECKS = (Mesh(8, (14,)), Mesh(8, (8, 8, 8), EDGES))
HIGHER = Mesh(10, (9, 10, 9), EDGES)


@dataclass
class Trial:
    record: dict
    motion: np.ndarray


def trace(drawing, elements, mesh, step):
    base, load = drawing(elements)
    model = prepare(base, mesh.panel, cuts=mesh.cuts, stock=mesh.stock)
    path = model.trace(load, step=step, steps=60, stop_after_turns=1, tolerance=1e-8)
    # A turning point on the equilibrium path can follow a lower bifurcation.
    result = path.buckling(orders=(0,), cyclic=True, rtol=0.0001)
    if result.factor is None:
        raise ArithmeticError(f"{drawing.__name__} {result.status} at {result.before.factor}")
    (mode,) = result.modes
    state = result.before.solution()
    reaction = state.reactions[:, 0, 0]
    row = dict(
        elements=elements,
        mesh=asdict(mesh),
        step=step,
        width=model.width,
        factor=result.factor,
        event="turn" if result.turn else "bifurcation",
        phase=mode._space.phase,
        sectors=model.repeats,
        before=result.before.factor,
        after=result.after.factor,
        axial_N=state.case.axial_force,
        pressure_Pa=state.case.pressure,
        support_N=reaction.tolist(),
        start_section_N=float(reaction[0] - state.case.axial_force),
        work=list(result.work[0]),
        residual=mode.residual,
        equilibrium=mode.equilibrium_residual,
        samples=result.sample_count,
        rejected=list(path.rejected),
        turn=path.turns[0].factor if path.turns else None,
        warnings=list(mode.resolution()[0].findings),
    )
    theta = np.arange(model.repeats * 32) * (2 * np.pi / (model.repeats * 32))
    return Trial(row, mode.at(theta)), result, state


def match(first, second):
    """Squared overlap at common meridian nodes, allowing the conjugate phase partner."""
    k, count = (first.record[name] for name in ("phase", "sectors"))
    if k != second.record["phase"] or count != second.record["sectors"]:
        return 0.0
    a, b = first.motion, second.motion
    n = np.gcd(len(a[0]) - 1, len(b[0]) - 1)
    a = a[:, :: (len(a[0]) - 1) // n]
    b = b[:, :: (len(b[0]) - 1) // n].ravel()
    columns = [a.ravel()]
    if k and 2 * k != count:
        columns.append(np.roll(a, len(a) // count, axis=0).ravel())
    q, _ = np.linalg.qr(np.column_stack(columns))
    return min(float(np.linalg.norm(q.T @ b) ** 2 / (b @ b)), 1.0)


def compare(a, b):
    change = abs(a.record["factor"] / b.record["factor"] - 1)
    overlap = match(a, b)
    same = a.record["event"] == b.record["event"]
    return dict(
        load_change=change,
        overlap=overlap,
        passed=bool(change < 0.001 and overlap >= 0.99 and same),
    )


def select(trials):
    """Keep the narrowest candidate that agrees with both angular checks."""
    refs = [trials[m] for m in CHECKS]
    if not compare(*refs)["passed"]:
        raise ArithmeticError("The angular checks disagree.")
    for mesh in CANDIDATES + CHECKS:
        if all(compare(trials[mesh], ref)["passed"] for ref in refs):
            return mesh
    raise ArithmeticError("No angular mesh passed.")


def solve(drawing, log):
    def run(n, mesh, step):
        trial, result, state = trace(drawing, n, mesh, step)
        log(trial.record)
        return trial, result, state

    trials = {m: run(24, m, 0.3)[0] for m in CANDIDATES + CHECKS}
    mesh = select(trials)
    log(dict(selected=asdict(mesh), checks=[compare(trials[mesh], trials[r]) for r in CHECKS]))
    previous = trials[mesh]
    passed = 0
    for n in (48, 96, 192):
        current, _, _ = run(n, mesh, 0.3)
        change = compare(previous, current)
        log(dict(meridian=change))
        passed = passed + 1 if change["passed"] else 0
        previous = current
        if passed >= 2:
            break
    if passed < 2:
        raise ArithmeticError("Meridian budget exhausted.")
    fine, result, state = run(n, mesh, 0.15)
    change = compare(current, fine)
    log(dict(path_step=change))
    if not change["passed"]:
        raise ArithmeticError("Smaller path steps changed the loss.")
    alternate = CHECKS[1] if mesh == CHECKS[0] else CHECKS[0]
    check, _, _ = run(n, alternate, 0.3)
    change = compare(fine, check)
    log(dict(final_angular=change))
    if change["passed"]:
        return result, state, None

    # A close pair can change order after meridian refinement. Require
    # the split mesh to repeat the shape in all three directions.
    if alternate != CHECKS[1] or n > 96:
        raise ArithmeticError("The last angular check changed the loss.")
    split, revised, updated = run(n, alternate, 0.15)
    tests = {
        "path_step": check,
        "higher_degree": run(n, HIGHER, 0.15)[0],
        "coarser_meridian": run(n // 2, alternate, 0.15)[0],
        # 192 elements with 57 paired columns crosses the 1 GiB band limit.
        "finer_meridian": run(3 * n // 2, alternate, 0.15)[0],
    }
    changes = {name: compare(split, test) for name, test in tests.items()}
    log(dict(split_checks=changes))
    if not all(row["passed"] for row in changes.values()):
        raise ArithmeticError("The competing modes remain unresolved.")
    log(dict(revised=asdict(alternate), phase=split.record["phase"]))
    return revised, updated, result
