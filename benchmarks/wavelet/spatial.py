"""Independent two-dimensional shell for the six-strip compression check.

No Tensyl imports. Use inches, lbf and clockwise arc length from the first
edge of one strip. The three unknowns follow the axial tangent, clockwise
tangent and outward normal. Open splines follow each coordinate of the
drawing. The two sides of a strip share position and radial slope.
"""

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import BSpline
from scipy.sparse import bmat, bsr_matrix, coo_matrix, csr_matrix
from scipy.sparse.linalg import LinearOperator, eigsh, splu

LENGTH = 162.0
THRUST = -1e6 / 6
# Order of derivatives in the two material coordinates x, y.
JET = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))


def sections(t, height, ring, stringer, sign, gauge, offset):
    """Integrate both walls from the drawing about the skin middle."""
    E, nu = 11e6, 0.33
    shear = E / (2 * (1 + nu))
    sheet = E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])

    def integrate(thickness, middle, Q):
        z = middle + thickness / np.sqrt(12) * np.array([-1, 1])
        axes = np.stack((np.ones(2), z))
        return np.kron(axes @ axes.T * (thickness / 2), Q)

    panel = integrate(t, 0.0, sheet)
    for axis, pitch in enumerate((stringer, ring)):
        q = np.zeros((3, 3))
        q[axis, axis] = E * t / pitch
        panel += integrate(height - t, sign * height / 2, q)
        panel[5, 5] += shear * (height - t) * t**3 / (12 * pitch)
    return np.stack((panel, integrate(gauge, offset, sheet)))


def variation(radius, q):
    """Coefficients of a quadratic expansion of the two fundamental forms."""
    u, a, b, c, e, d = np.moveaxis(q.reshape(-1, 6, 3), 1, 0)
    x, y, z = np.eye(3)

    def turn(v):
        return np.cross(-x, v) / radius

    # Transport a vector expressed in the moving material frame.
    d = d + turn(2 * b + turn(u))
    e = e + turn(a)
    b = b + turn(u)
    area = np.cross(a, y) + np.cross(x, b)
    n1 = area - (area @ z)[:, None] * z
    n2 = np.cross(a, b) - (area @ z)[:, None] * n1
    n2 -= ((n2 @ z) + 0.5 * np.sum(n1**2, axis=1))[:, None] * z

    def dot(left, r):
        return np.sum(left * r, axis=1)

    first = [a @ x, b @ y, a @ y + b @ x, -c @ z, -d @ z, -2 * (e @ z)]
    second = [
        dot(a, a),
        dot(b, b),
        2 * dot(a, b),
        -2 * dot(n1, c),
        2 * (n2 @ z / radius - dot(n1, d)),
        -4 * dot(n1, e),
    ]
    return np.stack(first), np.stack(second)


def forms(radius):
    """Polarize the quadratic work to obtain its symmetric matrix."""
    unit = np.eye(18)
    B, diagonal = variation(radius, unit)
    _, combined = variation(radius, unit[:, None, :] + unit[None, :, :])
    H = (combined.reshape(6, 18, 18) - diagonal[:, :, None] - diagonal[:, None, :]) / 2
    return B, H


def knots(length, n):
    # Half a cosine grading leaves several short spans at each edge.
    t = np.arange(n + 1) / n
    return length * (t + (1 - np.cos(np.pi * t)) / 2) / 2


class Axis:
    def __init__(self, breaks, degree, joint=None, extra=0):
        t = np.repeat(breaks, [degree + 1, *[1] * (len(breaks) - 2), degree + 1])
        if joint is not None:
            # C0 at the material change. Share the radial derivative separately.
            t = np.sort(np.r_[t, np.repeat(joint, degree - 1)])
        self.size = len(t) - degree - 1
        self.basis = BSpline(t, np.eye(self.size), degree)
        points, weights = np.polynomial.legendre.leggauss((3 * degree + 2) // 2 + extra)
        h = np.diff(breaks)[:, None] / 2
        self.points = (breaks[:-1, None] + h * (1 + points)).ravel()
        self.weights = (h * weights).ravel()
        self.values = self.at(self.points)
        i, j = np.nonzero(self.values[0].T @ self.values[0])
        self.rows, self.cols = i, j
        self.products = {
            (a, b): csr_matrix((left[:, i] * r[:, j]).T * self.weights)
            for a, left in enumerate(self.values)
            for b, r in enumerate(self.values)
        }

    def at(self, points):
        return tuple(self.basis(points, nu=d) for d in range(3))


def matrix(x, y, operators, fields):
    """Integrate products of overlapping shapes in the two directions."""
    blocks = np.zeros((len(x.rows), len(y.rows), 3, 3))
    for left, (dx, dy) in enumerate(JET):
        for r, (ex, ey) in enumerate(JET):
            for coeff, field in zip(operators, fields, strict=True):
                block = coeff[3 * left : 3 * left + 3, 3 * r : 3 * r + 3]
                if not block.any():
                    continue
                values = (y.products[dy, ey] @ (x.products[dx, ex] @ field).T).T
                for a, b in zip(*np.nonzero(block), strict=True):
                    blocks[:, :, a, b] += values * block[a, b]
    rows = (x.rows[:, None] * y.size + y.rows).ravel()
    cols = (x.cols[:, None] * y.size + y.cols).ravel()
    sort = np.argsort(rows, kind="stable")
    ptr = np.r_[0, np.bincount(rows).cumsum()]
    table = bsr_matrix((blocks.reshape(-1, 3, 3)[sort], cols[sort], ptr)).tocsr()
    return (table + table.T) * 0.5


@dataclass
class Patch:
    radius: float
    width: float
    abd: np.ndarray
    axial: int
    panel: int
    stock: int
    extra: int = 0

    def __post_init__(self):
        self.period = self.radius * np.pi / 3
        edges = np.r_[
            knots(self.width, self.stock)[:-1],
            self.width + knots(self.period - self.width, self.panel),
        ]
        self.x = Axis(knots(LENGTH, self.axial), 4, extra=self.extra)
        self.y = Axis(edges, 5, self.width, self.extra)
        self.seam = self.stock + 4
        self.dx = np.diff(edges)
        self.B, self.H = forms(self.radius)
        on_strip = self.y.points < self.width
        one = np.ones((len(self.x.points), 1))
        masks = [one * (~on_strip), one * on_strip]
        self.K = matrix(self.x, self.y, self.B.T @ self.abd @ self.B, masks)

    def restrict(self, phase):
        """Give the loaded cut a single uniform axial translation at phase zero."""
        rotation = (1, np.exp(1j * np.pi / 3), np.exp(2j * np.pi / 3), -1)[phase]
        nodes = np.arange(self.x.size * self.y.size * 3).reshape(self.x.size, self.y.size, 3)
        free = np.ones_like(nodes, bool)
        free[[0, -1]] = False
        free[[1, -2], :, 2] = False
        free[:, -1] = False
        free[:, [0, self.seam], 2] = False
        row = list(nodes[free])
        col = list(range(len(row)))
        val = [1.0] * len(row)
        index = np.cumsum(free.ravel()) - 1
        master = len(row)
        if phase == 0:
            row.extend(nodes[-1, :, 0])
            col.extend([master] * self.y.size)
            val.extend([1.0] * self.y.size)
        for i in range(1, self.x.size - 1):
            for c in (0, 1):
                row.append(nodes[i, -1, c])
                col.append(index[nodes[i, 0, c]])
                val.append(rotation)
            if i in (1, self.x.size - 2):
                continue
            # For open splines the endpoint slope is p times the adjacent
            # control point difference divided by the end span.
            for j, left, right, h, k, scale in (
                (
                    self.seam,
                    self.seam - 1,
                    self.seam + 1,
                    self.dx[self.stock - 1],
                    self.dx[self.stock],
                    1,
                ),
                (0, -2, 1, self.dx[-1], self.dx[0], 1),
                (-1, -2, 1, self.dx[-1], self.dx[0], rotation),
            ):
                row.extend([nodes[i, j, 2]] * 2)
                col.extend(index[nodes[i, [left, right], 2]])
                val.extend(
                    [scale * k / (h + k) / (rotation if j != self.seam else 1), scale * h / (h + k)]
                )
        return coo_matrix((val, (row, col)), shape=(nodes.size, master + int(phase == 0))).tocsr()

    def stress(self, q, x, y):
        sx, sy = self.x.at(x), self.y.at(y)
        coefficients = q.reshape(self.x.size, self.y.size, 3).transpose(2, 0, 1)
        jets = np.vstack([sx[i] @ coefficients @ sy[j].T for i, j in JET])
        strain = self.B @ jets.reshape(18, -1)
        C = self.abd[(y < self.width).astype(int)]
        return np.einsum("yij,jxy->ixy", C, strain.reshape(6, len(x), len(y)))

    def preload(self):
        P = self.restrict(0)
        K = (P.T @ self.K @ P).tocsc()
        load = np.zeros(K.shape[0])
        load[-1] = THRUST
        q = splu(K).solve(load)
        full = P @ q
        residual = np.linalg.norm(K @ q - load) / abs(THRUST)
        start = (self.K @ full).reshape(self.x.size, -1, 3)[0, :, 0].sum()
        s = self.stress(full, np.array([LENGTH / 2]), self.y.points)[:, 0]
        land = self.y.points < self.width
        share = (s[0] * self.y.weights)[land].sum()
        force = s[0] @ self.y.weights
        pickup = (share / self.width) / ((force - share) / (self.period - self.width))
        return full, dict(
            shortening=-q[-1],
            start_kip=6 * start / 1000,
            section_kip=6 * force / 1000,
            pickup=pickup,
            balance=residual,
        )

    def geometric(self, full):
        stress = self.stress(full, self.x.points, self.y.points)
        return matrix(self.x, self.y, self.H, stress)


def decompose(matrix):
    """Count pivots only with identical row and column permutations."""
    factor = splu(
        matrix.tocsc(),
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0,
        options={"SymmetricMode": True, "Equil": False},
    )
    pivots = factor.U.diagonal()
    if (
        not np.array_equal(factor.perm_r, factor.perm_c)
        or not np.isfinite(pivots).all()
        or np.max(abs(pivots.imag)) > 1e-7
        or min(abs(pivots.real)) < 1e-10
    ):
        raise ArithmeticError("The sparse factor could not establish inertia.")
    return factor, np.count_nonzero(pivots.real < 0)


def definite(matrix):
    factor, count = decompose(matrix)
    if count:
        raise ArithmeticError("Negative direction below the first reported load.")
    return factor


def inertia(matrix, retries=None):
    """An ambiguous complex pivot needs a separate real count at the same shift."""
    try:
        return decompose(matrix)[1]
    except ArithmeticError as exc:
        if not np.iscomplexobj(matrix):
            raise
        if retries is not None:
            retries.append(str(exc))
    real, imag = matrix.real, matrix.imag
    _, count = decompose(bmat([[real, -imag], [imag, real]], format="csc"))
    if count % 2:
        raise ArithmeticError("Real and imaginary copies gave an odd count.")
    return count // 2


def first(model, G, phase, count=3, gap=None, retries=None):
    P = model.restrict(phase)
    K = (P.conj().T @ model.K @ P).tocsc()
    G = (P.conj().T @ G @ P).tocsc()
    scale = 1 / np.sqrt(K.diagonal().real)
    K = K.multiply(scale).multiply(scale[:, None]).tocsr()
    G = G.multiply(scale).multiply(scale[:, None]).tocsr()
    factor = definite(K)
    op = LinearOperator(K.shape, matvec=factor.solve, dtype=K.dtype)
    seed = np.random.default_rng(895).standard_normal(K.shape[0])
    mu, v = eigsh(-G, k=count, M=K, Minv=op, which="LA", tol=1e-9, v0=seed)
    ix = np.argsort(-mu)
    v = v[:, ix]
    kg = G @ v
    elastic = K @ v
    loads = (v.conj() * elastic).sum(axis=0).real / -(v.conj() * kg).sum(axis=0).real
    errors = np.linalg.norm(elastic + kg * loads, axis=0) / np.linalg.norm(elastic, axis=0)
    if not (min(loads) > 0 and np.max(errors) < 1e-6):
        raise ArithmeticError(f"Unresolved spatial mode {errors}.")
    if inertia(K + loads[0] * (1 - 1e-6) * G, retries):
        raise ArithmeticError("The spatial search missed a lower mode.")
    if gap is not None:
        negatives = inertia(K + (gap / 1000) * G, retries)
        if negatives >= count or negatives != np.count_nonzero(loads * 1000 < gap):
            raise ArithmeticError("The spatial spectrum does not cover the gap.")
    return loads * 1000, P @ (scale[:, None] * v), max(errors)
