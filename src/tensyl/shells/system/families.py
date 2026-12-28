"""Lower bands for real perturbations on a periodically repeated shell.

The angular rule has already supplied all physical weights. Phase copies
carry the remaining mean over sectors. Assemble lower blocks in meridian
order, retaining the coupling between distinct circumferential orders.
"""

import numpy as np
from numba import prange

from tensyl.core.compiled import jit, parallel
from tensyl.shells.system.band import Band
from tensyl.shells.system.fourier import restriction


def split(orders, repeats) -> dict[int, tuple[int, ...]]:
    """A real wave contains both signs of its order."""
    groups = {}
    for n in orders:
        groups.setdefault(min(n % repeats, -n % repeats), []).append(n)
    return {k: tuple(group) for k, group in sorted(groups.items())}


def band_bytes(size, width, *, span=12) -> int:
    """Resident bytes of two lower bands and one factor, before eliminating supports."""
    return 3 * 8 * span * size * width**2


DIRECT_LIMIT = 1024**3


def direct_bytes(model, groups, *, paired=False):
    """Bound the widest real phase before eliminating end restraints."""
    extra = model.space.width - model.space.core
    band = model.base._band
    costs = []
    for k, group in groups.items():
        copies = 1 if not k or 2 * k == model.repeats else 2
        width = 2 * len(group) + (1 if k else -1) + copies * extra
        if k:
            width += copies * model.space.phase_extra
        if model.space.released and band.size % 6 == 0 and band.width % 6 == 0:
            # A sharp strip requires one cylinder with two open cuts.
            # Each node omits the constant in nonzero phases and excludes
            # the in-plane slope jumps from both normal coordinates.
            free = 6 * (width - int(bool(k))) - 2 * copies * model.space.released
            if paired and copies == 2:
                free //= 2
            costs.append(band_bytes(band.size // 6, free, span=band.width // 6))
        else:
            costs.append(band_bytes(band.size, width, span=band.width))
    return max(costs)


def constraints(base, case, space, *, omit_constant=False):
    """Real form of the pole constraints on cos and sin, with q = cos - i sin."""
    w = space.width
    fixed = np.zeros((base._mesh.size, w), bool)
    ties = []
    for j, order in enumerate(space.orders):
        bc = restriction(base, case, order)
        c = 2 * j - 1 if j else 0
        fixed[bc.fixed, c : c + (2 if j else 1)] = True
        for a, b, ratio in bc.ties:
            ties.extend(
                ((a * w + c + 1, b * w + c, ratio.imag), (a * w + c, b * w + c + 1, -ratio.imag))
            )
    if space.core < w:
        fixed[restriction(base, case, 3).fixed, space.core :] = True
    space.restrain_normal(fixed)
    if omit_constant:
        fixed[:, 0] = True
    return np.flatnonzero(fixed), tuple(ties)


def _coordinates(indices, w, fixed, ties, compact):
    n = (int(indices.max()) + 1) * w
    ids = np.arange(n)
    ids[fixed] = -1
    if compact:
        n -= len(fixed)
        free = ids >= 0
        ids[free] = np.arange(n)
    scale = np.ones(len(ids))
    for keep, remove, ratio in ties:
        ids[remove] = ids[keep]
        scale[remove] = ratio
    order = (indices[:, :, None] * w + np.arange(w)).reshape(len(indices), 12 * w)
    return ids[order], scale[order], n


@jit
def _angular(H, phi, K):
    # Collapse the angle and derivative axes. Twelve matrix products
    # then supply every lower block, including the cosine-sine terms.
    classes, copies, rows, _, w = phi.shape
    work = np.empty(3 * rows * 12 * w)
    result = np.empty(w * 12 * w)
    for z in range(copies):
        for i in range(12):
            # Keep each view contiguous for BLAS. Only the first i+1
            # blocks belong to the lower triangle of this block row.
            stop = (i + 1) * w
            projected = work[: 3 * rows * stop].reshape(3 * rows, stop)
            product = result[: w * stop].reshape(w, stop)
            basis = phi[(i % 6 // 4) % classes, z].reshape(3 * rows, w)
            for a in range(3):
                for t in range(rows):
                    for j in range(i + 1):
                        component = (j % 6 // 4) % classes
                        x, y, b = (
                            H[t, 12 * a + i, j],
                            H[t, 12 * a + i, 12 + j],
                            H[t, 12 * a + i, 24 + j],
                        )
                        for v in range(w):
                            projected[3 * t + a, w * j + v] = (
                                x * phi[component, z, t, 0, v]
                                + y * phi[component, z, t, 1, v]
                                + b * phi[component, z, t, 2, v]
                            )
            np.dot(basis.T, projected, product)
            for u in range(w):
                for v in range(stop):
                    K[i * w + u, v] += product[u, v]


@jit(inline="always")
def _constant(H, gram, i, j, K):
    w = gram.shape[-1]
    block = gram[(i % 6 // 4) % len(gram), (j % 6 // 4) % len(gram)]
    for a in range(3):
        for b in range(3):
            h = H[0, 12 * a + i, 12 * b + j]
            if h != 0.0:
                for u in range(w):
                    for v in range(w):
                        K[i * w + u, j * w + v] += h * block[a, b, u, v]


@parallel
def _project(H, phases, grams, blocks):
    for e in prange(len(blocks)):
        rule = 0 if len(phases) == 1 else np.int64(e)
        if len(grams):
            for i in range(12):
                for j in range(i + 1):
                    _constant(H[e], grams[rule], i, j, blocks[e])
        else:
            _angular(H[e], phases[rule], blocks[e])


@jit
def _scatter(band, ids, factors, blocks):
    for e in range(len(ids)):
        for i in range(ids.shape[1]):
            row = ids[e, i]
            if row < 0:
                continue
            for j in range(i + 1):
                col = ids[e, j]
                if col < 0:
                    continue
                # When a pole tie collapses two distinct columns onto
                # one diagonal, both off-diagonal entries contribute.
                value = blocks[e, i, j] * factors[e, i] * factors[e, j]
                if row == col and i != j:
                    value *= 2
                band[abs(row - col), min(row, col)] += value


class StripBand(Band):
    """Assemble a real preload without storing an index per stiffness entry."""

    def assemble(self, local, *, diagonal=1.0):
        free = np.arange(self.size)
        free[self.fixed] = -1
        ids = free[self.indices]
        band = np.zeros((self.width, self.size), order="F")
        _scatter(band, ids, np.ones(ids.shape), local)
        band[0, self.fixed] = diagonal
        return band


def compact_elastic(blocks, indices, width, fixed, ties):
    """Restrict the preload element matrices to the free perturbation coordinates."""
    ids, scale, n = _coordinates(indices, width, fixed, ties, True)
    band = np.zeros((_height(ids, n), n), order="F")
    _scatter(band, ids, scale, blocks)
    return band


def _height(ids, n):
    # A restrained slot has index -1. Count only the actual free span.
    last = ids.max(axis=1)
    first = np.where(ids < 0, n, ids).min(axis=1)
    return max(1, int(np.max(last - first)) + 1)


def _joint_matrices(joint, force, weights):
    """Restrict the first and second variations to the two incident end slots."""
    if joint is None:
        return {}
    if weights is None:
        weights = joint._weights(force)
    w = joint.w
    transforms = {}
    for index, e in enumerate(joint.j.elements):
        T = (
            np.einsum("kbi,aw->kabiw", joint.j.D[index], joint.value)
            + np.einsum("kbi,aw->kabiw", joint.j.A[index], joint.derivative)
        ).reshape(2, -1, 6, 12 * w)
        change = np.einsum("kab,kabi->kai", joint.grad[index], T)
        P = None
        if np.any(change):
            P = np.eye(12 * w)
            slots = (np.array([3, 9])[:, None] * w + np.arange(w)).ravel()
            P[slots] += (joint.projection.T @ change).reshape(2 * w, -1)
        hess = joint.H[index] * weights[index, ..., None, None]
        flat = T.reshape(-1, 12 * w)
        transforms[e] = (P, flat.T @ (hess @ T).reshape(flat.shape))
    return transforms


def _rules(phases, rows, columns):
    phi = np.asarray(phases)
    if phi.ndim == 4:
        phi = phi[None, ...]
    elif phi.ndim == 6:
        phi = phi.swapaxes(1, 2).reshape(phi.shape[0], phi.shape[2], -1, 3, phi.shape[-1])
    if phi.ndim != 5 or phi.shape[-2] != 3 or (rows != 1 and rows != phi.shape[2]):
        raise ValueError("Mismatch between angular rules and meridian blocks.")
    phi = phi[:, None]
    if columns is not None:
        phi = phi @ columns[None, :, None, None]
    if rows == 1:
        # The unstressed wall is uniform within each integration strip.
        # Combine angular products once for all elements sharing that rule.
        n, c, w = phi.shape[0], phi.shape[1], phi.shape[-1]
        flat = phi.reshape(n, c, -1, 3 * w)
        gram = flat.swapaxes(-2, -1)[:, :, None] @ flat[:, None]
        gram = gram.reshape(n, c, c, 3, w, 3, w).swapaxes(4, 5)
        return phi, np.ascontiguousarray(gram)
    return np.ascontiguousarray(phi), np.empty((0, 0, 0, 3, 3, 0, 0))


@jit
def complete(blocks):
    """Mirror the combined elastic triangle for reactions and nonzero restraints."""
    for K in blocks:
        for i in range(len(K)):
            for j in range(i):
                K[j, i] = K[i, j]


def add_elastic(blocks, H, phases):
    """Accumulate only the lower triangle until the last strip has contributed."""
    phi, gram = _rules(phases, H.shape[1], None)
    _project(H, phi, gram, blocks)


def _accumulate(band, ids, scale, terms, width, transforms, columns):
    # Restrict the staging area for the dense element blocks even if
    # the caller feeds a whole meridian at once.
    chunk = max(1, (32 * 1024**2) // (8 * (12 * width) ** 2))
    for span, H, phases in terms:
        first, stop, stride = span.indices(len(ids))
        phi, grams = _rules(phases, H.shape[1], columns)
        if (
            stride != 1
            or stop - first != len(H)
            or phi.shape[-1] != width
            or len(phi) not in (1, len(H))
            or H.shape[2:] != (36, 36)
        ):
            raise ValueError("Incompatible element slice or phase basis.")
        for start in range(0, len(H), chunk):
            part = slice(start, min(start + chunk, len(H)))
            elements = slice(first + part.start, first + part.stop)
            blocks = np.zeros((part.stop - start, 12 * width, 12 * width))
            _project(
                H[part],
                phi if len(phi) == 1 else phi[part],
                grams if len(grams) <= 1 else grams[part],
                blocks,
            )
            for e, (P, _) in transforms.items():
                if P is not None and elements.start <= e < elements.stop:
                    K = blocks[e - elements.start]
                    K[:] = P.T @ (np.tril(K) + np.tril(K, -1).T) @ P
            _scatter(band, ids[elements], scale[elements], blocks)


def assemble(
    terms,
    indices,
    width,
    fixed,
    *,
    diagonal,
    joint=None,
    force=None,
    weights=None,
    ties=(),
    compact=False,
    columns=None,
):
    """Accumulate weighted sector terms directly into a Fortran lower band.

    Each term supplies a slice, physical blocks and phase bases. With just
    one block per element, supply the angular weights as square roots on
    the bases. Compact storage omits fixed rows from the eigenproblem.
    """
    ids, scale, n = _coordinates(indices, width, fixed, ties, compact)
    if compact:
        height = _height(ids, n)
    else:
        height = (int(np.max(indices[:, -1] - indices[:, 0])) + 1) * width
    band = np.zeros((height, n), order="F")
    transforms = _joint_matrices(joint, force, weights)
    _accumulate(band, ids, scale, terms, width, transforms, columns)
    for e, (_, curvature) in transforms.items():
        _scatter(band, ids[e : e + 1], scale[e : e + 1], curvature[None])
    if not compact:
        band[0, fixed] = diagonal
    return band
