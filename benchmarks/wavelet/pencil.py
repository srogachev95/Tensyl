"""Same fixed-reference shell pencil for every angular space. Compression only."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_solve_banded, cholesky_banded, get_blas_funcs
from scipy.sparse.linalg import LinearOperator, eigsh

from benchmarks.orthogrid_cylinders import DIMENSIONS, INCREMENT, land, model
from tensyl.shells.element.energy import hessian
from tensyl.shells.element.mesh import interpolate

from .space import orthogonalize, raw

# Phase conventions for the mirror-symmetric geometry. Axial and radial
# columns obey f(-theta) = conj(f(theta)). Hoop columns change sign too.
SPIN = np.tile([1, 1, 1, 1, 1j, 1j], 2)
FORCE = INCREMENT.axial_force / (2 * np.pi)


@dataclass(frozen=True)
class Case:
    side: str = "inward"
    design: int = 1
    width: float = 4.0
    thickness: float = 0.325
    eccentricity: float = 0.0
    elements: int = 24
    uniform: bool = False

    def __post_init__(self):
        if self.side not in {"inward", "outward"} or self.design not in (1, 2, 3):
            raise ValueError("Unknown NASA drawing.")
        if (
            not 0 < self.width < 100
            or not self.thickness > 0
            or self.elements < 2
            or self.elements % 2
        ):
            raise ValueError("Check the width, gauge and meridian.")


def shape_operator(shape):
    """Map three angular jets of twelve coordinates into the 18 field entries."""
    q = len(shape)
    t = np.zeros((q, 18, 36))
    s = shape.reshape(q, 9, 12)
    t[:, :9, :12] = s
    t[:, 9:15, 12:24] = s[:, :6]
    t[:, 15:, 24:] = s[:, :3]
    return t


def variations(radius):
    """One unit resultant at a time gives strain Jacobian and Hessians."""
    ref = np.array([radius, 1.0, 0.0, 0.0, 0.0, 0.0])
    b, h = np.empty((6, 18)), np.empty((6, 18, 18))
    for i, offset in enumerate(-np.eye(6)):
        hessian(np.zeros(18), ref, np.zeros((6, 6)), offset, np.zeros(2), b[i], h[i])
    return b, h


class Barrel:
    """One straight extrusion with constant meridian elements and two ABDs."""

    def __init__(self, case):
        self.case = case
        base = model(case.design, case.side, elements=case.elements)
        mesh = base._mesh
        self.section = base.assembly.parts["wall"]
        radius = mesh.reference[0, 0, 0]
        self.edge = case.width / (2 * radius)
        self.ne = case.elements
        panel = mesh.abd[0]
        strip = land(
            DIMENSIONS[case.design - 1][0],
            case.side,
            thickness=case.thickness,
            eccentricity=case.eccentricity,
        ).abd
        self.abd = np.stack([panel, panel if case.uniform else strip])
        if not np.allclose(mesh.shape, mesh.shape[0], atol=1e-12):
            raise ValueError("Requires the uniform cylinder mesh.")
        b, h = variations(radius)
        t = shape_operator(mesh.shape[0])
        self.B = b @ t
        self.Bmid = (
            b
            @ shape_operator(interpolate(self.section, np.array([0]), np.array([0.0]))[1][:, 0])[0]
        )
        self.meridian_weights = mesh.weights[0]
        self.elastic = np.einsum(
            "qci,rcd,qdj,q->rij", self.B, self.abd, self.B, self.meridian_weights, optimize=True
        )
        self.initial = (t[:, None].swapaxes(-2, -1) @ h @ t[:, None]) * self.meridian_weights[
            :, None, None, None
        ]
        self.initial = self.initial.reshape(-1, 36, 36)

    def stress(self, q, phi, theta, mid=False):
        a = q.reshape(self.ne + 1, 6, -1)
        local = np.concatenate([a[:-1], a[1:]], axis=1) * SPIN[None, :, None]
        if mid:
            local = local[self.ne // 2 : self.ne // 2 + 1]
        field = (local @ phi.transpose(2, 1, 0).reshape(len(phi[0, 0]), -1)).real
        field = (
            field.reshape(len(local), 12, 3, -1).transpose(0, 2, 1, 3).reshape(len(local), 36, -1)
        )
        B = self.Bmid[None] if mid else self.B
        strain = np.einsum("qci,eit->eqct", B, field, optimize=True)
        C = self.abd[(abs(theta) < self.edge).astype(int)]
        return np.einsum("tij,eqjt->eqit", C, strain, optimize=True)


def blocks(left, right, operator, coeff):
    """Project separated meridian matrices onto a pair of angular spaces.

    operator[c,36,36] multiplies coeff[e,c,angle], with angular weights
    already included. Taking the real part is exact by mirror symmetry.
    """
    ne, nc, nt = coeff.shape
    nl, nr = left.shape[-1], right.shape[-1]
    out = np.zeros((ne, 144, nl * nr))
    phase = SPIN.conj()[:, None] * SPIN[None, :]
    for i in range(3):
        for j in range(3):
            kernel = operator[:, 12 * i : 12 * i + 12, 12 * j : 12 * j + 12]
            if not np.any(kernel):
                continue
            prod = (left[:, i, :, None].conj() * right[:, j, None, :]).reshape(nt, -1)
            for k, g in ((phase.real, prod.real), (-phase.imag, prod.imag)):
                v = (kernel * k).reshape(nc, 144).T
                rows = np.flatnonzero(v.any(axis=1))
                if len(rows):
                    moments = coeff @ np.ascontiguousarray(g)
                    out[:, rows] += v[rows] @ moments
    return out.reshape(ne, 12, 12, nl, nr).transpose(0, 1, 3, 2, 4).reshape(ne, 12 * nl, 12 * nr)


def band(block, ne, fixed, elastic):
    """Scatter the diagonal and first lower block into LAPACK lower storage."""
    b = block.shape[-1] // 2
    diag = np.zeros((ne + 1, b, b))
    diag[:-1] += block[:, :b, :b]
    diag[1:] += block[:, b:, b:]
    lower = block[:, b:, :b]
    a = np.zeros(((ne + 1) * b, 2 * b))
    aa = a.reshape(ne + 1, b, 2 * b)
    i, j = np.tril_indices(b)
    aa[:, j, i - j] = diag[:, i, j]
    j = np.arange(b)[:, None]
    aa[:-1, j, b + np.arange(b) - j] = lower.swapaxes(1, 2)
    row = np.arange(2 * b)
    f = np.flatnonzero(fixed)
    a[f] = 0
    col = f[:, None] - row
    i, j = np.nonzero(col >= 0)
    a[col[i, j], j] = 0
    if elastic:
        a[f, 0] = 1
    return a.T


def apply_band(a, x):
    return get_blas_funcs("sbmv", (a,))(len(a) - 1, 1.0, a, x, lower=1)


def factor(a):
    return cholesky_banded(a, lower=True, check_finite=False)


def _inverse_mode(L, G, initial, count):
    """Return the largest eigenpairs of L^-1 (-G) L^-T."""
    solve, mult = get_blas_funcs(("tbsv", "sbmv"), (L,))
    k = len(L) - 1
    n = L.shape[1]

    def action(x):
        y = solve(k, L, x, lower=1, trans=1)
        y = mult(k, -1.0, G, y, lower=1)
        return solve(k, L, y, lower=1)

    op = LinearOperator((n, n), matvec=action, dtype=float)
    mu, vec = eigsh(op, k=count, which="LA", ncv=max(12, count * 3), tol=2e-10, v0=initial)
    if mu[0] <= 0:
        raise ArithmeticError("Missing positive multiplier.")
    return 1 / mu[::-1], np.array([solve(k, L, v, lower=1, trans=1) for v in vec.T[::-1]])


def modes(K, G, count=1):
    """Find a stable shift by short Lanczos, then check the first root from below."""
    n = K.shape[1]
    if not 0 < count < n or not np.isfinite(K).all() or not np.isfinite(G).all():
        raise ValueError("Check the mode count and matrix entries.")
    x = np.random.default_rng(37).standard_normal(n)
    L = factor(K)
    solve, mult = get_blas_funcs(("tbsv", "sbmv"), (L,))
    b = len(K) - 1
    # A short tridiagonal projection supplies a shift only, never a search bound.
    v = x / np.linalg.norm(x)
    last = np.zeros_like(x)
    T = np.zeros((12, 12))
    for i in range(len(T)):
        y = solve(b, L, v, lower=1, trans=1)
        y = mult(b, -1.0, G, y, lower=1)
        y = solve(b, L, y, lower=1) - last
        T[i, i] = v @ y
        y -= T[i, i] * v
        norm = np.linalg.norm(y)
        if norm == 0:
            T = T[: i + 1, : i + 1]
            break
        if i + 1 < len(T):
            T[i, i + 1] = T[i + 1, i] = norm
        last, v = norm * v, y / norm
    largest = np.linalg.eigvalsh(T)[-1]
    shift = 0.98 / largest if largest > 0 else 0.0
    for _ in range(16):
        try:
            L = factor(K + shift * G)
            break
        except np.linalg.LinAlgError:
            shift *= 0.92
    else:
        raise ArithmeticError("No stable shift found.")
    lam, vec = _inverse_mode(L, G, x, count)
    lam += shift
    factor(K + lam[0] * (1 - 1e-7) * G)
    try:
        factor(K + lam[0] * (1 + 1e-7) * G)
    except np.linalg.LinAlgError:
        pass
    else:
        raise ArithmeticError("First loss not bracketed.")
    resid = 0.0
    for y, load in zip(vec, lam, strict=True):
        a = apply_band(K, y)
        r = a + load * apply_band(G, y)
        resid = np.maximum(resid, np.linalg.norm(r) / np.linalg.norm(a))
        y /= np.sqrt(y @ a)
    if not resid < 1e-5:
        raise ArithmeticError(f"Unresolved eigenpair {resid:g}")
    return lam, vec, float(resid)


class Family:
    def __init__(self, barrel, space, k, theta, weights, *, jets=False):
        self.k, self.theta, self.weights = k, theta, weights
        self.barrel, self.space = barrel, space
        a = raw(theta, barrel.edge, k, space)
        # At high cutoff almost the whole Bernoulli polynomial is already
        # represented. Evaluate its small remainder before scaling it up.
        self.projection = None
        if space.project:
            m = len(range(-space.order + k, space.order + 1, 6))
            self.projection = ((a[:, 0, :m].conj().T * weights) @ a[:, 0, m:]).real
            self._subtract(a)
        if jets:
            if space.kind != "split":
                raise ValueError("Use the derivative metric only on the split reference.")
            # Keep the column order. The constant stays first, and neither
            # released slope can enter any preceding smooth column.
            stacked = a.transpose(1, 0, 2).reshape(-1, 1, a.shape[-1])
            self.change, self.condition = orthogonalize(stacked, np.tile(weights, 3))
        else:
            self.change, self.condition = orthogonalize(a, weights)
        self.phi = a @ self.change
        w = self.width = self.phi.shape[-1]
        fixed = np.zeros((barrel.ne + 1, 6, w), bool)
        fixed[[0, -1], :, :] = np.array([1, 0, 1, 1, 1, 0])[None, :, None]
        if k == 0:
            fixed[-1, 0, 0] = False
        if space.release:
            fixed[:, 2:4, -2:] = True
        self.fixed = fixed.ravel()
        regions = abs(theta) < barrel.edge
        self.regions = np.stack([~regions, regions])[None] * weights
        self.local = blocks(self.phi, self.phi, barrel.elastic, self.regions)
        self.K = band(self.local, barrel.ne, self.fixed, True)

    def _subtract(self, a):
        if self.projection is not None:
            m = self.projection.shape[0]
            a[:, :, m:] -= a[:, :, :m] @ self.projection

    def at(self, theta):
        a = raw(theta, self.barrel.edge, self.k, self.space)
        self._subtract(a)
        return a @ self.change

    def equilibrium(self):
        if self.k != 0:
            raise ValueError("Only the periodic family carries end thrust.")
        rhs = np.zeros(self.K.shape[1])
        rhs[-6 * self.width] = FORCE
        q = cho_solve_banded((factor(self.K), True), rhs)
        residual = np.linalg.norm(apply_band(self.K, q) - rhs) / abs(FORCE)
        if not residual < 1e-7:
            raise ArithmeticError(f"Unbalanced preload {residual:g}")
        return q, float(residual)

    def geometric(self, stress):
        loads = stress.reshape(self.barrel.ne, -1, len(self.theta)) * self.weights
        local = blocks(self.phi, self.phi, self.barrel.initial, loads)
        return band(local, self.barrel.ne, self.fixed, False)
