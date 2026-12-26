"""Small-mesh audit of residual ranking against exhaustive angular trials.

For this check we can afford the full Schur complement and a separate
band solve for each candidate. The ranking has no access to split results.
"""

from dataclasses import asdict, replace
from time import perf_counter

import numpy as np
from scipy.linalg import solveh_banded
from scipy.sparse import block_diag, csr_array

from tensyl.shells.analysis import prestress
from tensyl.shells.analysis.cluster import at_load
from tensyl.shells.solve.correction import incremental
from tensyl.shells.system import families

from .integration import INCREMENT, Barrel, Case, Fit, drawing, emit
from .selection import PANELS, STOCK


def mask(model, space):
    fixed, ties = families.constraints(
        model.base, INCREMENT, space, omit_constant=bool(space.phase)
    )
    if ties:
        raise ValueError("Unexpected pole tie.")
    free = np.ones((model.base._mesh.size, space.width), bool)
    free.flat[fixed] = False
    return free


def embed(model, old, new, active):
    # The newly scaled columns need not start with the old ones.
    transform = new.transfer(old, np.eye(old.width)).T
    retained, added = [], []
    for a, b in zip(mask(model, old), active, strict=True):
        x = transform[b][:, a]
        if not len(x):
            continue
        if x.shape[1] and np.linalg.matrix_rank(x) != x.shape[1]:
            raise ArithmeticError("A retained trace was lost.")
        q = np.linalg.qr(x, mode="complete")[0]
        retained.append(csr_array(q[:, : x.shape[1]]))
        added.append(csr_array(q[:, x.shape[1] :]))
    return block_diag(retained, format="csr"), block_diag(added, format="csr")


def dense(band):
    K = np.zeros((band.shape[1],) * 2)
    for j, d in enumerate(band):
        i = np.arange(len(d) - j)
        K[i + j, i] = K[i, i + j] = d[: len(i)]
    return K


def correct(band, retained, added, residuals):
    K = dense(band)
    a, b = retained.T @ K, added.T @ K
    r = np.asarray(residuals).T
    step = incremental(a @ retained, a @ added, b @ added, retained.T @ r, added.T @ r)
    correction = retained @ step.retained + added @ step.added
    direct = solveh_banded(band, r, lower=True)
    error = np.linalg.norm(correction - direct, axis=0) / np.maximum(
        np.linalg.norm(direct, axis=0), 1e-12
    )
    if max(error) > 1e-6:
        raise ArithmeticError(f"Unresolved Schur check {max(error):g}.")
    return np.sqrt(step.work), max(error)


def axial(bar, space, active):
    # Axial resultant per length at the strip center on the right of midspan.
    jet = space.at(np.array([0.0]))[0]
    row = (bar.abd[1, 0] @ bar.Bmid).reshape(3, 12).T @ jet
    out = np.zeros(active.shape)
    start = 6 * (bar.ne // 2)
    out[start : start + 12] = row
    return out[active]


def inspect(old, group, new, zero, space, bar):
    active = mask(new.model, space)
    G, K, _, _ = prestress._bands(new, zero, space, None)
    if K.shape[1] > 2400:
        raise MemoryError("Use a small verification mesh for dense Schur checks.")
    U, V = embed(new.model, group.space, space, active)
    residuals = []
    details = {}
    if not space.phase:
        q = space.transfer(group.space, old._q.reshape(-1, group.space.width))[active]
        f = new.model._forces(INCREMENT, ()).reshape(active.shape)[active]
        r = f - prestress.dsbmv(len(K) - 1, 1.0, K, q, lower=1)
        residuals.append(r / np.sqrt(q @ f))
        measurement = axial(bar, space, active)
        adjoint = solveh_banded(K, measurement, lower=True)
        predicted = adjoint @ r

        def read(s):
            return s.at("wall", u=0.5, theta=0.0, region="land").membrane_force[0]

        actual = read(new) - read(old)
        details.update(predicted=predicted, actual=actual)
        if not np.isclose(predicted, actual, rtol=1e-5, atol=1e-7):
            raise ArithmeticError("The adjoint misses the change in axial resultant.")
    for value, v in zip(group.spectrum.values, group.amplitudes, strict=True):
        x = space.transfer(group.space, v)[active]
        kx = prestress.dsbmv(len(K) - 1, 1.0, K, x, lower=1)
        gx = prestress.dsbmv(len(G) - 1, 1.0, G, x, lower=1)
        residuals.append((kx - gx / value) / np.sqrt(x @ kx))
    score, error = correct(K, U, V, residuals)
    return dict(phase=space.phase, scores=score.tolist(), relative_error=error, **details)


def evaluate(base, order, fit):
    return base.fourier(range(0, order + 1, 6), enrichment=fit).solve(INCREMENT, geometry="linear")


def crossing(state, n):
    mode = state.linear_buckling(orders=range(n + 1))
    if not mode.factor_interval:
        raise ArithmeticError("Missing candidate bound.")
    return dict(
        load=1000 * mode.factor, residual=mode.residual, phases=[asdict(f) for f in mode.families]
    )


def trial(case):
    base = drawing(case)
    bar = Barrel(case)
    fit = Fit(reflect=True)
    old = evaluate(base, 12, fit)
    first = old.linear_buckling(orders=range(13))
    if not first.factor_interval:
        raise ArithmeticError("Missing initial bound.")
    gap = first.factor * 1.001
    groups = at_load(old, range(13), gap, extract=True)
    trials = []
    for name, n, candidate in [
        ("orders", 18, fit),
        ("stock", 12, replace(fit, details=STOCK)),
        ("panels", 12, replace(fit, details=PANELS)),
        ("degree", 12, replace(fit, stock=8, panel=9)),
        ("all", 12, replace(fit, details=STOCK + PANELS)),
    ]:
        start = perf_counter()
        new = evaluate(base, n, candidate)
        zero, full, parts, _ = prestress._spaces(new, tuple(range(n + 1)), None)
        phases = []
        for k, group in groups.items():
            space = (
                zero.space
                if k == 0
                else zero.space.extend(
                    (0, *parts[k]), zero.angles * 6, 1, cutoff=full.cutoff, phase=k
                )
            )
            phases.append(inspect(old, group, new, zero, space, bar))
        cost = perf_counter() - start
        row = dict(
            name=name, seconds=cost, phases=phases, score=max(max(p["scores"]) for p in phases)
        )
        for paired in (True, False):
            try:
                state = new if paired else evaluate(base, n, replace(candidate, reflect=False))
                search = crossing(state, n)
                row.update(load=search["load"], search=search)
                break
            except (ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
                row.setdefault("rejected", []).append(dict(paired=paired, diagnostic=str(exc)))
        else:
            row["status"] = "unresolved"
        trials.append(row)
    return dict(initial=1000 * first.factor, gap=gap * 1000, trials=trials)


if __name__ == "__main__":
    for sample in (
        Case(elements=4),
        Case("outward", 2, 8.0, 0.18, 1.0, elements=4),
        Case("inward", 3, 6.0, 0.325, elements=4),
    ):
        try:
            emit(**asdict(sample), **trial(sample))
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            emit(**asdict(sample), status="unresolved", diagnostic=str(exc))
