"""Check the force carried by each side of a weld at both cuts under compression."""

from dataclasses import asdict, replace

import numpy as np

from tensyl.shells.analysis.linear_selection import _challenges
from tensyl.shells.drawing.loads import ConvergenceError

from .integration import INCREMENT, Case, drawing, emit
from .symmetry import PAIRED


def measure(base, edge, order, fit):
    """The corner force per inch and the integrated cut have separate tests."""
    state = base.fourier(range(0, order + 1, 6), enrichment=fit).solve(INCREMENT, geometry="linear")
    means, corners = [], []
    applied = INCREMENT.axial_force
    errors = [abs(float(state.reactions[0, 0, 0]) / applied)]
    sections = []
    quadrature = []
    for u, side in ((0, "right"), (1, "left")):
        rows = [
            state.pickup("wall", u=u, side=side, quadrature=q).row(0, named=True) for q in (36, 72)
        ]
        for row in rows:
            total = row["land_force"] + row["acreage_force"]
            errors.append(abs(total / applied - 1))
        sections.append(rows[-1]["land_force"] + rows[-1]["acreage_force"])
        for key in ("land_mean", "acreage_mean", "pickup"):
            means.append(rows[-1][key])
            quadrature.append(abs(rows[0][key] / rows[1][key] - 1))
        for region in ("land", "acreage"):
            point = state.at("wall", u=u, theta=[-edge, edge], side=side, region=region)
            corners.extend(point.membrane_force[:, 0].tolist())
    if not np.isfinite([*means, *corners, *errors, *quadrature]).all():
        raise ArithmeticError("Nonfinite force at a cut.")
    return dict(
        elements=len(base._mesh.indices),
        order=order,
        fit=asdict(fit),
        means=means,
        corners=corners,
        applied=applied,
        start=float(state.reactions[0, 0, 0]) - applied,
        sections=sections,
        imbalance=max(errors),
        quadrature=max(quadrature),
    )


def changes(a, b):
    def relative(key):
        old, new = np.asarray(a[key]), np.asarray(b[key])
        return float(np.max(abs(new - old) / np.maximum(abs(old), abs(new))))

    return dict(means=relative("means"), corners=relative("corners"))


def assess(history, checks):
    """The length test comes first. Each further comparison can reject either reading."""
    comparisons = [r["change"] for r in history[-2:] + checks]
    comparisons.extend(r["previous"] for r in checks if "previous" in r)
    balance = max(r["imbalance"] for r in history[-2:] + checks)
    quadrature = max(r["quadrature"] for r in history[-2:] + checks)
    worst = {key: max(r[key] for r in comparisons) for key in ("means", "corners")}
    return dict(
        worst=worst,
        balanced=balance <= 1e-6 and quadrature <= 1e-6,
        **{k: v <= 0.005 and balance <= 1e-6 and quadrature <= 1e-6 for k, v in worst.items()},
    )


def trial(case, cluster):
    history, checks = [], []
    result = dict(**asdict(case), cluster=cluster, history=history, checks=checks)
    try:
        for n in (24, 48, 96, 192, 384):
            base = drawing(replace(case, elements=n)).remesh(cluster={"wall": cluster})
            edge = case.width / (2 * base._mesh.reference[0, 0, 0])
            row = measure(base, edge, 36, PAIRED)
            if history:
                row["change"] = changes(history[-1], row)
            history.append(row)
            if len(history) >= 3 and assess(history, [])["means"]:
                break
        else:
            return dict(result, reason="mesh_limit")
        for reference in history[-2:]:
            mesh = base.remesh(elements={"wall": reference["elements"]})
            previous = {}
            trials = [("order", 42, PAIRED), ("order", 48, PAIRED)]
            if reference is row:
                trials.extend((axis, 36, fit) for axis, fit in _challenges(PAIRED))
            for axis, order, fit in trials:
                challenge = measure(mesh, edge, order, fit)
                challenge.update(axis=axis, change=changes(reference, challenge))
                if axis in previous:
                    challenge["previous"] = changes(previous[axis], challenge)
                previous[axis] = challenge
                checks.append(challenge)
        return dict(result, reason="tested", **assess(history, checks))
    except (ArithmeticError, ConvergenceError, np.linalg.LinAlgError) as exc:
        return dict(result, reason=str(exc))


if __name__ == "__main__":
    for case in (Case("inward"), Case("outward")):
        for spacing in (None, "both"):
            emit(**trial(case, spacing))
