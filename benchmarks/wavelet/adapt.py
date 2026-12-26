"""Resolve both the pre-stress and the first loss in each cyclic family."""

from dataclasses import dataclass, replace
from time import perf_counter

import numpy as np
from scipy.linalg import cho_solve_banded

from .pencil import FORCE, SPIN, Barrel, Family, band, blocks, factor, modes
from .space import Space, detail, orthogonalize, quadrature


@dataclass
class State:
    space: Space
    families: list[Family]
    q: np.ndarray
    loads: np.ndarray
    vectors: list[np.ndarray]
    metrics: dict


def _readings(family, q):
    barrel, theta = family.barrel, family.theta
    edge = barrel.edge
    mid = barrel.stress(q, family.phi, theta, True)[0, 0, 0]
    w = family.regions[0]
    means = (w @ mid) / w.sum(axis=1)
    radius = barrel.case.width / (2 * edge)
    eps = 1e-10 * edge
    x = edge + np.array([-eps, eps])
    x = np.r_[-x[::-1], x]
    result = barrel.stress(q, family.at(x), x, True)[0, 0]
    reaction = family.local[0, 0] @ q[: 12 * family.width]
    return dict(
        shortening=-q[-6 * family.width],
        pickup=means[1] / means[0],
        section_kip=2 * np.pi * radius * (family.weights @ mid) / 1000,
        moment_jump=result[4, 2] - result[4, 3],
        hoop_jump=result[1, 2] - result[1, 3],
        reaction_kip=reaction * (2 * np.pi / 1000),
    )


def solve(barrel: Barrel, space: Space, *, extra=0, count=1, jets=False):
    """Full end-to-end solution, retaining vectors for testing off the mesh."""
    start = perf_counter()
    theta, w = quadrature(space, barrel.edge, extra)
    families = [Family(barrel, space, k, theta, w, jets=jets) for k in range(4)]
    zero = families[0]
    q, balance = zero.equilibrium()
    stress = barrel.stress(q, zero.phi, theta)
    readings = _readings(zero, q)
    roots, vecs, errors = [], [], []
    for family in families:
        lam, v, res = modes(family.K, family.geometric(stress), count)
        roots.append(lam)
        vecs.append(v)
        errors.append(res)
    loads = np.array(roots)
    first = loads[:, 0] * 1000
    dim = [int(np.sum(~f.fixed)) for f in families]
    metrics = dict(
        kip=min(first),
        phase=int(first.argmin()),
        families=first.tolist(),
        dofs=dim[0] + 2 * dim[1] + 2 * dim[2] + dim[3],
        preload_dofs=dim[0],
        quadrature=len(w),
        condition=max(f.condition for f in families),
        balance=balance,
        eigen_residual=max(errors),
        **readings,
    )
    metrics["solve_s"] = perf_counter() - start
    return State(space, families, q, loads, vecs, metrics)


def _apply(family, right, vector, theta, stress=None, load=0.0):
    """Unintegrated virtual work, with all three angular derivative slots."""
    barrel = family.barrel
    a = vector.reshape(barrel.ne + 1, 6, -1)
    local = np.concatenate([a[:-1], a[1:]], axis=1) * SPIN[None, :, None]
    v = local @ right.transpose(2, 1, 0).reshape(family.width, -1)
    v = v.reshape(barrel.ne, 12, 3, -1).transpose(0, 2, 1, 3).reshape(barrel.ne, 36, -1)
    mask = abs(theta) < barrel.edge
    out = barrel.elastic[0] @ v
    out[:, :, mask] = barrel.elastic[1] @ v[:, :, mask]
    if stress is not None:
        # Avoid a dense array of 36x36 blocks at every angular point.
        s = stress.reshape(barrel.ne, -1, len(theta))
        for c, H in enumerate(barrel.initial):
            out += (H @ v) * (load * s[:, c, None, :])
    return out.reshape(barrel.ne, 3, 12, -1) * SPIN.conj()[None, None, :, None]


def _compliance(barrel, phi, weights, theta, work, active=None, constrained=False):
    """Elastic compliance of the omitted-work residual, with optional rebalancing."""
    ne = barrel.ne
    if active is not None:
        phi = np.concatenate([active, phi], axis=-1)
        phi = phi @ orthogonalize(phi, weights)[0]
    w = phi.shape[-1]
    where = abs(theta) < barrel.edge
    regions = np.stack([~where, where])[None] * weights
    a = blocks(phi, phi, barrel.elastic, regions)
    fixed = np.zeros((ne + 1, 6, w), bool)
    fixed[[0, -1]] = np.array([1, 0, 1, 1, 1, 0])[None, :, None]
    if active is not None and constrained:
        fixed[-1, 0, 0] = False
    K = band(a, ne, fixed.ravel(), True)
    force = np.einsum("eiaj,jik,j->eak", work, phi.conj(), weights, optimize=True).real
    rhs = np.zeros_like(fixed, dtype=float)
    rhs[:-1] += force[:, :6]
    rhs[1:] += force[:, 6:]
    if active is not None:
        # Galerkin residual is zero in the retained coordinates. This
        # also cancels the applied axial force on the free end mean.
        rhs[:, :, : active.shape[-1]] = 0.0
    rhs[fixed] = 0.0
    r = rhs.ravel()
    return float(np.sqrt(max(r @ cho_solve_banded((factor(K), True), r), 0.0)))


WINDOW = (-1, 0, 0)


def trial(theta, edge, k, cell, order):
    if cell != WINDOW:
        return detail(theta, edge, k, cell)
    n = np.arange(order + 1, order + 7)
    n = np.r_[-n, n]
    freq = 1j * n[n % 6 == k]
    return np.exp(theta[:, None, None] * freq) * freq ** np.arange(3)[:, None]


def scores(state, candidates, *, extra=0, relax=False):
    """Each candidate is tested in isolation with its own elastic stiffness."""
    barrel = state.families[0].barrel
    if relax and state.space.release:
        raise ValueError("Relaxed estimator assumes the same continuity in every component.")
    probe = state.space.add([cell for cell in candidates if cell != WINDOW])
    if WINDOW in candidates:
        probe = replace(probe, order=probe.order + 6)
    theta, w = quadrature(probe, barrel.edge, extra)
    phi = state.families[0].at(theta)
    stress = barrel.stress(state.q, phi, theta)
    scores = np.zeros((len(candidates), 5))
    for k, f in enumerate(state.families):
        right = f.at(theta)
        work = [
            _apply(f, right, v, theta, stress, lam)
            for lam, v in zip(state.loads[k], state.vectors[k], strict=True)
        ]
        if k == 0:
            energy = state.q[-6 * f.width] * FORCE
            preload = _apply(f, right, state.q, theta) / np.sqrt(energy)
        for i, cell in enumerate(candidates):
            p = trial(theta, barrel.edge, k, cell, state.space.order)
            active = right if relax else None
            if k == 0:
                p[:, 0] -= w @ p[:, 0]
                scores[i, 0] = _compliance(barrel, p, w, theta, preload, active, True)
            scores[i, 1 + k] = max(
                _compliance(barrel, p, w, theta, y, active, k == 0) for y in work
            )
    if not np.all(np.isfinite(scores)):
        raise ArithmeticError("Invalid detail work.")
    return scores


def adapt(
    barrel, space, *, passes=4, depth=7, tolerance=1e-4, count=1, extra=0, grow=False, relax=False
):
    """Select the strongest mirror pair, preserving sector and reflection symmetry.

    The indicator is a screening heuristic. Keep evidence for the first
    untested details when the refinement budget is exhausted.
    """
    if passes < 1 or depth < 1 or tolerance < 0:
        raise ValueError("Invalid refinement controls.")
    cumulative = 0.0
    for step in range(passes):
        start = perf_counter()
        state = solve(barrel, space, extra=extra, count=count)
        candidates = space.candidates(depth + 1)
        if grow:
            candidates = (*candidates, WINDOW)
        s = scores(state, candidates, extra=extra, relax=relax)
        i, j = np.unravel_index(np.argmax(s), s.shape)
        nxt = candidates[i]
        status = "refine"
        if s[i, j] <= tolerance:
            status = "indicator_small"
        elif nxt[1] >= depth:
            status = "depth_limit"
        elif step + 1 == passes:
            status = "pass_limit"
        cumulative += perf_counter() - start
        state.metrics.update(
            step=step,
            cells=space.cells,
            next=nxt,
            indicator=float(s[i, j]),
            drive=int(j) - 1,
            preload_score=float(max(s[:, 0])),
            mode_score=float(s[:, 1:].max()),
            status=status,
            adaptive_s=cumulative,
        )
        yield state
        if status != "refine":
            break
        space = replace(space, order=space.order + 6) if nxt == WINDOW else space.add([nxt])
