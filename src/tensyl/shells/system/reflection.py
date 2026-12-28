"""Reflection through a repeated strip or a mirrored polynomial partition.

For a paired phase let C advance one sector and alpha be its phase angle.
J = (C - cos(alpha) I) / sin(alpha) commutes with both pencil matrices
and exchanges the two reflection parities. Each real mode in one parity
therefore has an independent partner in the other. Periodic and alternating
phases have no such map. Always keep both parities there.
"""

from dataclasses import dataclass

import numpy as np

from tensyl.core.compiled import jit


def _symmetric(abd):
    # Reflection changes the sign of the two engineering shear entries.
    # A 90-degree rib can leave a roundoff-size coupling.
    scale = np.sqrt(np.diag(abd))
    cross = np.ix_([0, 1, 3, 4], [2, 5])
    return bool(np.all(abs(abd[cross]) <= 1e-14 * np.outer(scale, scale)[cross]))


def _mirrored(intervals):
    for patch in intervals:
        kind = patch.owner.rsplit(":", 1)[-1]
        other = {"stock": "stock", "left": "right", "right": "left"}[kind]
        cells = {(level, 2**level - i - 1) for level, i in patch.cells}
        if not any(p.owner.endswith(":" + other) and set(p.cells) == cells for p in intervals):
            return False
    return True


def _partners(lands, angle):
    """Match the reflected centre and the complete linear section of every strip."""
    partners = []
    for a in lands:
        for i, b in enumerate(lands):
            if (
                abs(np.sin((a.angle + b.angle - 2 * angle) / 2)) < 1e-14
                and a.width == b.width
                and a.span == b.span
                and a.quadrature == b.quadrature
                and np.array_equal(a.wall.abd, b.wall.abd)
            ):
                partners.append(i)
                break
        else:
            return None
    if any(partners[j] != i for i, j in enumerate(partners)):
        return None
    return partners


def axis(model, case, loads=()):
    """Return a reflection axis only for the admitted linear preload and trial space."""
    if not getattr(model.enrichment, "reflect", False):
        return None
    base = model.base
    if (
        loads
        or case.loads
        or model.pattern_loads
        or case.pressure_gradient
        or case.delta_temperature
        or case.stage_inputs
        or base.is_graph
        or len(base.assembly.parts) != 1
        or base.start is None
        or base.end is None
        or not model._projection.fixed_partition
    ):
        return None
    if case.pressure and model.space.released:
        return None
    lands = list(model.regions.values())
    (shell,) = base.assembly.parts.values()
    if not _symmetric(shell.wall.abd) or not all(_symmetric(land.wall.abd) for land in lands):
        return None
    if any(land.count != model.repeats for land in lands):
        return None
    if model.space.complete_partition:
        angle = model.space.reflection_angle
        return angle if all(land.angle == angle for land in lands) else None
    if not model.space.released and (
        len(lands) != 1 or lands[0].start or lands[0].end != 1 or not model.space.intervals
    ):
        return None
    intervals = model.space.intervals
    if len(lands) == 1:
        return lands[0].angle if _mirrored(intervals) else None
    # Separate continuous strips can lose rotational repetition and still
    # have a mirror through a land. Shared edges and local detail cells
    # need their own trace pairing. Leave those to the full pencil.
    if model.repeats != 1 or any(p.shared_end or p.cells for p in intervals):
        return None
    for land in lands:
        if _partners(lands, land.angle) is not None:
            return land.angle
    return None


def check_preload(zero, angle):
    """Reject symmetry breaking in the actual displacement, slope and curvature."""
    space = zero.space
    q = zero.local.reshape(-1, space.width)
    signs = np.tile([1, 1, 1, 1, -1, -1], len(q) // 6)
    reflected = space.at(2 * angle - space.theta)
    for j in range(3):
        a = space.phi[:, j] @ q.T
        b = reflected[:, j] @ q.T * ((-1) ** j * signs)
        if np.linalg.norm(a - b) > 1e-7 * np.linalg.norm(a):
            raise ArithmeticError("The preload breaks reflection symmetry.")


def _mirror(theta, angle, repeat):
    # Evaluate the involution by reversing the ordered rule. Re-evaluating
    # the same point a few ulps away amplifies cancellation in narrow lands.
    first = np.argmin(abs(np.sin(repeat * (theta + theta[0] - 2 * angle) / 2)))
    index = (first - np.arange(len(theta))) % len(theta)
    if np.max(abs(np.sin(repeat * (theta[index] + theta - 2 * angle) / 2))) > 1e-12:
        raise ArithmeticError("Reflection requires a symmetric quadrature.")
    return index


def _blocks(space, angle):
    """Resolve the two parities separately within each constrained scalar block."""
    index = _mirror(space.theta, angle, space.repeat)
    if not np.allclose(space.weights, space.weights[index], rtol=1e-11, atol=0):
        raise ArithmeticError("Reflection requires a symmetric quadrature.")
    weight = np.sqrt(space.weights[:, None])
    w = space.width
    ends = (1, space.core, w - space.released, w)
    for start, stop in zip(ends[:-1], ends[1:], strict=True):
        if stop == start:
            continue
        block = slice(start, stop)
        values = weight * space.phi[:, 0, block]
        R = np.linalg.lstsq(values, values[index], rcond=None)[0]
        eigen, vectors = np.linalg.eigh((R + R.T) / 2)
        if not np.allclose(abs(eigen), 1, rtol=0, atol=1e-7):
            raise ArithmeticError("The angular block is not closed under reflection.")
        yield block, vectors[:, eigen > 0], vectors[:, eigen < 0]


def _columns(space, angle):
    """Conjugate pairs need equal dimensions and no constant."""
    w = space.width
    cols = np.zeros((2, w, (w - 1) // 2))
    for block, even, odd in _blocks(space, angle):
        if even.shape != odd.shape:
            raise ArithmeticError("The angular block has no complete pair of reflection parities.")
        start, stop = block.start, block.stop
        selected = slice(start // 2, stop // 2)
        cols[0, block, selected] = even
        cols[1, block, selected] = odd
    return cols


@dataclass(slots=True)
class Pair:
    """Axial and radial slots use one parity, azimuthal slots the other."""

    columns: np.ndarray
    free: np.ndarray
    retained: np.ndarray
    terms: tuple | None = None

    @property
    def width(self):
        return self.columns.shape[-1]

    @property
    def fixed(self):
        return np.flatnonzero(~self.retained)

    def expand(self, v):
        """Lift a vector or an action back into the original free-coordinate order."""
        q = np.zeros(self.retained.shape)
        q[self.retained] = v
        full = np.empty(self.free.shape)
        for i in range(6):
            full[i::6] = q[i::6] @ self.columns[i // 4].T
        return full[self.free]


@jit
def _fold(H, other, keep, mirror, same):
    # Each physical angular jet changes sign with the derivative order
    # and once more for hoop motion. The two parity signs cancel in work.
    signs = np.ones(36)
    signs[12:24] = -1
    for i in range(36):
        if i % 6 >= 4:
            signs[i] *= -1
    out = np.empty((len(H), len(keep), 36, 36))
    for e in range(len(H)):
        for k in range(len(keep)):
            a = keep[k]
            b = mirror[a]
            for i in range(36):
                for j in range(36):
                    v = H[e, a, i, j]
                    if not same or a != b:
                        v += signs[i] * signs[j] * other[e, b, i, j]
                    out[e, k, i, j] = v
    return out


def folded(projection, cache, angle):
    """Sum both weighted physical Hessians before projecting either parity."""

    def fold(span, rule, term):
        mirror = _mirror(rule.theta, angle, projection.space.repeat)
        keep = np.flatnonzero(np.arange(len(mirror)) <= mirror)
        return span, _fold(term.H, term.H, keep, mirror, True), rule.theta, keep

    yield fold(slice(None), projection.space, cache.main)
    strips = projection.strips
    partners = _partners([s.band for s in strips], angle)
    if partners is None:
        raise ArithmeticError("No matching strip across the reflection plane.")
    for i, j in enumerate(partners):
        if i > j:
            continue
        span, term = cache.strips[i]
        strip = strips[i]
        if i == j:
            yield fold(span, strip, term)
            continue
        # The mirror of a whole land is the opposite land in reverse
        # integration order. Both contributions use their actual weights.
        other = strips[j]
        if (
            span != other.indices
            or strip.theta.shape != other.theta.shape
            or np.max(abs(np.sin((strip.theta + other.theta[::-1] - 2 * angle) / 2))) > 1e-12
            or not np.allclose(strip.weights, other.weights[..., ::-1], rtol=1e-11, atol=0)
        ):
            raise ArithmeticError("Reflection requires matching strip quadratures.")
        keep = np.arange(len(strip.theta))
        H = _fold(term.H, cache.strips[j][1].H, keep, keep[::-1].copy(), False)
        yield span, H, strip.theta, slice(None)


def halves(space, angle, free, *, terms=None):
    """Split a periodic or alternating pencil. Keep any admissible constant."""
    blocks = list(_blocks(space, angle))
    width = max(
        1 + sum(even.shape[1] for _, even, _ in blocks),
        sum(odd.shape[1] for _, _, odd in blocks),
    )
    columns = np.zeros((2, space.width, width))
    columns[0, 0, 0] = 1.0
    for j in range(2):
        start = 1 - j
        for block, even, odd in blocks:
            vectors = odd if j else even
            stop = start + vectors.shape[1]
            columns[j, block, start:stop] = vectors
            start = stop
    result = []
    for basis in (columns, columns[::-1]):
        retained = np.zeros((len(free), width), dtype=bool)
        for i in range(6):
            # A basis column must be wholly free or wholly restrained.
            weights = free[i::6] @ (basis[i // 4] ** 2)
            if np.any((weights > 1e-12) & (weights < 1 - 1e-12)):
                raise ArithmeticError("Reflection would violate an angular constraint.")
            retained[i::6] = weights > 0.5
        result.append(Pair(basis, free, retained, terms))
    if sum(p.retained.sum() for p in result) != free.sum():
        raise ArithmeticError("The two parities do not span the entire constrained space.")
    return result


def pair(space, angle, size, fixed, ties):
    """Intersect the reflection basis with the actual cut and slope constraints."""
    if ties or space.pair is None or space.pair.shape[1] != 2:
        raise ValueError("Reflection pairing needs a conjugate phase pair without pole ties.")
    columns = _columns(space, angle)
    free = np.ones((size, space.width), dtype=bool)
    free.flat[fixed] = False
    if np.any(free[:, 0]) or np.any(free[:, 1::2] != free[:, 2::2]):
        raise ArithmeticError("Cannot pair the constrained angular coordinates.")
    retained = free[:, 1::2]
    for i in range(6):
        # Every retained vector and its opposite parity must satisfy the
        # original conditions. Half the dimension is then sufficient.
        for mask in np.unique(free[i::6], axis=0):
            if np.any(columns[:, ~mask][:, :, mask[1::2]]):
                raise ArithmeticError("Reflection would violate an angular constraint.")
    return Pair(columns, free, retained)
