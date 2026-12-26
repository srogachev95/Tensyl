"""Angular trial spaces on a mirror-symmetric sixty-degree sector.

The central sector runs from -30 to 30 degrees. A cell in the panel can
wrap around its boundary. Jets are value and first two theta derivatives.
"""

from dataclasses import dataclass, replace

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import eval_jacobi, roots_legendre

from tensyl.shells.element.mesh import hermite_basis
from tensyl.shells.system.angular import jets

PERIOD = np.pi / 3
Cell = tuple[int, int, int]  # strip (0), acreage (1) or edge (2), level, position


@dataclass(frozen=True)
class Space:
    kind: str = "fixed"
    order: int = 24
    cells: tuple[Cell, ...] = ()
    degrees: tuple[int, int] = (8, 20)
    rounding: float = 0.002
    project: bool = False

    def __post_init__(self):
        if self.kind not in {"plain", "fixed", "wave", "hybrid", "split", "sharp"}:
            raise ValueError("Unknown trial space")
        if self.order < 6 or self.order % 6 or min(self.degrees) < 4:
            raise ValueError("Use a positive multiple of six and degrees of at least four.")
        if not 0 < self.rounding < 0.25:
            raise ValueError("Invalid edge rounding.")
        if self.project and self.kind == "split":
            raise ValueError("The split polynomials have no Fourier block.")
        if len(set(self.cells)) != len(self.cells):
            raise ValueError("Duplicate refinement.")
        for tag, level, j in self.cells:
            if tag not in (0, 1, 2) or level < 0 or not 0 <= j < max(1, 2**level // 2):
                raise ValueError("Invalid cell.")
            if tag == 2 and j:
                raise ValueError("An edge detail is centered on the seam boundary.")
            if level and (tag, level - 1, j // 2) not in self.cells:
                raise ValueError("Refine a parent first.")

    def candidates(self, limit):
        """One representative of each mirror pair, including self-mirrors."""
        possible = {(0, 0, 0), (1, 0, 0), (2, 0, 0)}
        for tag, level, j in self.cells:
            if level + 1 < limit:
                possible.add((tag, level + 1, 2 * j))
                if level and tag != 2:
                    possible.add((tag, level + 1, 2 * j + 1))
        return tuple(sorted(possible.difference(self.cells)))

    def add(self, cells):
        return replace(self, cells=(*self.cells, *cells))

    @property
    def release(self):
        return self.kind in ("sharp", "split")


@dataclass(frozen=True)
class Fitted(Space):
    """Sharp linear traces and clamped polynomials for the peer comparison.

    Reach is a fraction of the *half* clear panel measured from each edge.
    Zero adds land functions only. Minus one uses the entire panel once
    to test the rank of the combined space.
    """

    kind: str = "sharp"
    reach: float = 0.0

    def __post_init__(self):
        super().__post_init__()
        if self.kind != "sharp" or not (self.reach == -1 or 0 <= self.reach <= 1):
            raise ValueError("Check the sharp-edge trial and panel reach.")

    def bubbles(self, theta, edge, k):
        yield _bubbles(theta, edge, k, 0, self.degrees[0])
        if self.reach == -1:
            yield _bubbles(theta, edge, k, 1, self.degrees[1])
        elif self.reach:
            half = self.reach * (PERIOD / 2 - edge) / 2
            right = _bubbles(theta - (edge + half), half, k, 0, self.degrees[1])
            yield _parity(right)


def cell_geometry(cell, edge):
    tag, level, j = cell
    if tag == 2:
        return edge, min(edge, PERIOD / 2 - edge) / 2**level
    length = PERIOD - 2 * edge if tag else 2 * edge
    step = length / 2**level
    start = edge if tag else -edge
    return start + (j + 0.5) * step, step / 2


def quadrature(space, edge, extra=0):
    """Integrate actual material, rounding and wavelet breaks separately."""
    cuts = {0.0, edge, PERIOD / 2}
    if isinstance(space, Fitted) and 0 < space.reach < 1:
        cuts.add(edge + space.reach * (PERIOD / 2 - edge))
    if space.kind in ("fixed", "hybrid"):
        d = min(2 * edge, PERIOD - 2 * edge) * space.rounding
        cuts.update([edge - d, edge + d])
    for cell in space.cells:
        x, h = cell_geometry(cell, edge)
        cuts.add(abs(x))
        if cell[0] == 2:
            cuts.update((x - h, x + h))
    cuts = sorted(cuts)
    points, weights = [], []
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        if space.kind == "split":
            count = 2 * space.degrees[int(a >= edge)] + 2
        else:
            count = 9 + int(np.ceil(1.3 * space.order * (b - a)))
            if isinstance(space, Fitted):
                degree = max(space.degrees) if space.reach else space.degrees[0]
                count = max(count, 2 * degree + 2)
        x, w = roots_legendre(count + extra)
        points.extend((b + a + (b - a) * x) / 2)
        weights.extend(w * ((b - a) / (2 * PERIOD)))
    return np.r_[-np.array(points)[::-1], points], np.r_[weights[::-1], weights]


def _parity(a):
    """Two real coordinates for a function and its reflected conjugate."""
    b = a[::-1].conj() * np.array([1, -1, 1])[None, :, None]
    return np.concatenate([a + b, 1j * (a - b)], axis=-1)


def detail(theta, edge, k, cell):
    """Interpolatory Hermite wavelets for midpoint value and slope.

    Each parent interval contributes two cardinal functions, zero with
    zero slope at both ends. The dual surplus annihilates every cubic.
    """
    center, h = cell_geometry(cell, edge)
    copy = np.rint((theta - center) / PERIOD)
    x = (theta - center - copy * PERIOD) / h
    active = abs(x) < 1
    y = x[active]
    # On each child use the shared midpoint value and h-scaled slope.
    jet = np.stack(hermite_basis(np.where(y < 0, y + 1, y), 0.0), axis=1)
    a = np.zeros((len(x), 3, 2), complex)
    a[active] = np.where((y < 0)[:, None, None], jet[:, :, 2:], jet[:, :, :2])
    a /= h ** np.arange(3)[None, :, None]
    a *= np.exp(1j * k * PERIOD * copy)[:, None, None]
    if cell[1] or cell[0] == 2:
        return _parity(a)
    return a * np.exp(1j * k * PERIOD * cell[0] / 2) * np.array([1, 1j])


def _edge_columns(theta, edge, k, rounding):
    """Bloch sum of the production periodic B3, B4 and rounded B2."""
    copies = np.arange(6)
    z = np.exp(1j * k * PERIOD * copies)
    a = jets(theta, edge + copies * PERIOD, 6 * PERIOD, rounding)
    return _parity(a.reshape(len(theta), 3, -1, 6) @ z)


def _trace(theta, edge, k, release=False):
    """Shared value and slope at the right land boundary or a land-only slope."""
    copy = np.rint(theta / PERIOD)
    theta = theta - copy * PERIOD
    phase = np.exp(1j * k * PERIOD * copy)[:, None, None]
    inside = abs(theta) <= edge
    h = np.where(inside, 2 * edge, PERIOD - 2 * edge)
    y = np.where(inside, theta + edge, (theta - edge) % PERIOD) / h
    phi = np.stack(hermite_basis(y, 0.0), axis=1)
    pair = np.where(inside[:, None, None], phi[:, :, 2:], phi[:, :, :2])
    pair[:, :, 1] *= h[:, None]
    pair /= h[:, None, None] ** np.arange(3)[None, :, None]
    if release:
        return _parity(pair[:, :, 1:] * inside[:, None, None]) * phase
    wrap = np.where(theta < -edge, np.exp(-1j * k * PERIOD), 1.0)
    return _parity(pair * wrap[:, None, None]) * phase


def _bubbles(theta, edge, k, tag, degree):
    """Clamped Jacobi bubbles on the entire land or panel."""
    center, h = cell_geometry((tag, 0, 0), edge)
    copy = np.rint((theta - center) / PERIOD)
    y = (theta - center - copy * PERIOD) / h
    mask = abs(y) < 1
    x = y[mask, None]
    n = np.arange(degree - 3)
    a = np.zeros((len(theta), 3, len(n)), complex)
    p = eval_jacobi(n, 4, 4, x)
    dp = (n + 9) / 2 * eval_jacobi(np.maximum(n - 1, 0), 5, 5, x) * (n >= 1)
    dd = (n + 9) * (n + 10) / 4 * eval_jacobi(np.maximum(n - 2, 0), 6, 6, x) * (n >= 2)
    b, db, ddb = (1 - x * x) ** 2, 4 * x * (x * x - 1), 12 * x * x - 4
    a[mask, 0] = b * p
    a[mask, 1] = (db * p + b * dp) / h
    a[mask, 2] = (ddb * p + 2 * db * dp + b * dd) / h**2
    return a * np.exp(1j * k * (center + PERIOD * copy))[:, None, None] * (1j**n)


def raw(theta, edge, k, space):
    """Evaluate on a reflection-paired grid, also for one-sided recovery."""
    if not np.allclose(theta, -theta[::-1], atol=1e-14, rtol=0):
        raise ValueError("Pair the samples under reflection.")
    if space.kind == "split":
        trace = _trace(theta, edge, k)
        if k == 0:  # the symmetric value column is identically one
            trace[:, :, 0] = [1, 0, 0]
        parts = [trace, *(_bubbles(theta, edge, k, i, p) for i, p in enumerate(space.degrees))]
    else:
        n = np.arange(-space.order, space.order + 1)
        n = sorted(n[n % 6 == k], key=abs)
        freq = 1j * np.array(n)
        parts = [np.exp(theta[:, None, None] * freq) * freq ** np.arange(3)[:, None]]
        if space.kind in ("fixed", "hybrid"):
            d = min(2 * edge, PERIOD - 2 * edge) * space.rounding
            parts.append(_edge_columns(theta, edge, k, d))
        if space.kind == "sharp":
            # The B3/B4 pair keeps displacement and normal continuous.
            parts.append(_edge_columns(theta, edge, k, 0.0))
    parts.extend(detail(theta, edge, k, cell) for cell in space.cells)
    if isinstance(space, Fitted):
        parts.extend(space.bubbles(theta, edge, k))
    if space.release:
        parts.append(_trace(theta, edge, k, release=True))
    return np.concatenate(parts, axis=-1)


def orthogonalize(a, weights):
    """QR in the real reflection coordinates, preserving the constant first."""
    x = a[:, 0] * np.sqrt(weights[:, None])
    x = np.vstack([x.real, x.imag])
    norms = np.linalg.norm(x, axis=0)
    if np.min(norms) <= 0:
        raise ArithmeticError("Zero column.")
    r = np.linalg.qr(x / norms, mode="r")
    cond = np.linalg.cond(r)
    if not cond < 1e10:
        raise ArithmeticError(f"Angular rank loss {cond:g}")
    change = solve_triangular(r, np.eye(len(r))) / norms[:, None]
    change[:, 0] *= np.sign(change[0, 0])
    error = np.linalg.norm((x @ change).T @ (x @ change) - np.eye(len(r)), np.inf)
    if not error < 1e-6:
        raise ArithmeticError(f"Angular Gram error {error:g}")
    return change, cond
