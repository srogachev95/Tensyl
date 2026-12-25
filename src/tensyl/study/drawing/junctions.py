"""Transport the ring frame and differentiate its physical endpoint trace."""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, identity

from tensyl.shells.drawing.topology import Attachment
from tensyl.shells.system.junction import endpoint_motion

from .basis import frame, hoop
from .mesh import inside


def _node(z, info):
    # Cartesian D, Dθ, Dθθ follow the reference ring. Resolve each in
    # the rotating frame before differentiating the physical end map.
    r, offset, tx, tr, t = info
    c, s = jnp.cos(t), jnp.sin(t)
    R = jnp.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])
    S = jnp.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]])
    a = R @ z[:3]
    da = R @ z[3:6] + S @ a
    dda = R @ z[6:9] + 2 * S @ da - S @ S @ a
    y = jnp.concatenate([a, z[9:10], z[15:19], z[11:13], da])
    dy = jnp.concatenate([da, z[10:11], z[19:23], z[13:15], dda])

    def branch(v):
        x, e, u, b, h, w = endpoint_motion(v, info[:4])
        return jnp.array([[x, u, h], [tx * e - tr * b, tr * e + tx * b, w]])

    v, d = jax.jvp(branch, (y,), (dy,))
    return jnp.stack([v @ R, (d - v @ S.T) @ R], axis=1).ravel()


_maps = jax.jit(jax.vmap(lambda z, data: (_node(z, data), jax.jacfwd(_node)(z, data))))
_second = jax.jit(jax.vmap(jax.hessian(lambda z, data, f: _node(z, data) @ f)))


def blockdiag(blocks):
    n, a, b = blocks.shape
    i, j, k = np.nonzero(blocks)
    return coo_matrix((blocks[i, j, k], (i * a + j, i * b + k)), shape=(n * a, n * b)).tocsr()


def matrix(law):
    k = np.asarray(law.stiffness)
    if k.ndim == 1:
        k = np.diag(k)
    return Attachment(matrix=k).stiffness


class Coordinates:
    """Share only the coordinates on a tied interval. Free nodes remain independent."""

    def __init__(self, m):
        self.m = m
        n = len(m.theta) - 1
        count = 0

        def allocate(size):
            nonlocal count
            count += size
            return np.arange(count - size, count)

        def fixed(size):
            return np.full(size, -1)

        mapping = []
        simple = []
        self.info = []
        self.lines = {}
        self.arcs = {}
        self.springs = []
        self.outputs = []
        self.raw = {}
        assigned = set()

        def put(store, rows, cols, values=1.0):
            a, b, c = np.broadcast_arrays(rows, cols, values)
            store.extend(
                (i, j, v)
                for i, j, v in zip(a.ravel(), b.ravel(), c.ravel(), strict=True)
                if j >= 0 and v != 0
            )

        for name, sides in m.rings.items():
            joint = m.study.rings.get(name)
            hold = m.study.supports.get(name, "free")
            if joint and joint.sides[0] in joint.attachments:
                raise ValueError("Use the continuous side as the ring reference.")
            edge = m.edges[m.sides[sides[0]]]
            if len(edge) != n:
                raise ValueError("Use an intact reference ring at a notch.")
            radius = m.radius[name]
            ring = []
            for _ in range(n):
                d = fixed(6) if hold != "free" else allocate(6)
                spin = fixed(2) if hold == "clamped" else allocate(2)
                ring.append(np.r_[d, spin])
            ring = np.array(ring)
            self.lines[name] = ring
            for side in sides:
                side_edges = m.edges[m.sides[side]]
                laws = joint.attachments.get(side) if joint else None
                intervals = (
                    m.arc_map(laws, [side])
                    if laws is not None
                    else {j: ("continuous", None) for j in side_edges}
                )
                self.arcs[side] = intervals
                g = m.geometry(side)
                tie = set()
                elastic = set()
                for j, (_, law) in intervals.items():
                    if law is not None and law.kind == "free":
                        continue
                    active = tie if law is None or law.kind == "tied" else elastic
                    active.update([j, (j + 1) % n])
                relative = {j: fixed(8) if j in tie else allocate(8) for j in sorted(tie | elastic)}
                self.raw[side] = {}
                for j, slip in relative.items():
                    node = m.nodes[*m.sides[side], j]
                    if node in assigned:
                        raise ValueError("Repeated station on a ring.")
                    assigned.add(node)
                    self.outputs.append(node)
                    offset = 23 * len(self.info)
                    self.info.append([radius, float(g.radius) - radius, *g.tangent, m.theta[j]])
                    rows = np.arange(offset, offset + 23)
                    put(mapping, rows[:6], ring[j, :6])
                    put(mapping, rows[9:11], ring[j, 6:])
                    put(mapping, rows[11:15], allocate(4))
                    put(mapping, rows[15:], slip)
                    for element, local in (((j - 1) % n, 1.0), (j, 0.0)):
                        a, b = m.theta[element : element + 2]
                        dd = hoop(a, b, np.array([a + (b - a) * local]))[2][0]
                        pair = ring[[element, (element + 1) % n], :6].reshape(4, 3)
                        put(mapping, rows[6:9], pair, dd[:, None] * 0.5)
                    self.raw[side][j] = (node, slip)
                for j, (_, law) in intervals.items():
                    if law is None or law.kind != "elastic":
                        continue
                    idx = np.r_[relative[j], relative[(j + 1) % n]]
                    a, b = m.theta[j : j + 2]
                    x, w = np.polynomial.legendre.leggauss(8)
                    h = hoop(a, b, a + (b - a) * (x + 1) / 2)[0]
                    gram = (h.T * w) @ h * radius * (b - a) / 2
                    self.springs.append((idx, np.kron(gram, matrix(law))))
        polar = {}
        for (k, i, j), node in m.nodes.items():
            if node in assigned:
                continue
            rows = node * 12 + np.arange(12)
            if m.profiles[k](m.bounds[k][i]).radius != 0:
                put(simple, rows, allocate(12))
            else:
                if (k, i) not in polar:
                    polar[k, i] = allocate(9)
                x, y, z = polar[k, i].reshape(3, 3)
                t = m.theta[j]
                put(simple, rows[:3], x)
                put(simple, rows[6:9], y, np.cos(t))
                put(simple, rows[6:9], z, np.sin(t))
                put(simple, rows[9:], y, -np.sin(t))
                put(simple, rows[9:], z, np.cos(t))
        self.size = count

        def sparse(items, length):
            if not items:
                return csr_matrix((length, count))
            i, j, v = zip(*items, strict=True)
            return coo_matrix((v, (i, j)), shape=(length, count)).tocsr()

        self.info = np.asarray(self.info)
        self.map = sparse(mapping, 23 * len(self.info))
        self.simple = sparse(simple, len(m.nodes) * 12)
        self.take = identity(len(m.nodes) * 12, format="csr")[
            (np.asarray(self.outputs, int)[:, None] * 12 + np.arange(12)).ravel()
        ]
        terms = []
        for ids, block in self.springs:
            i, j = np.nonzero(block)
            use = (ids[i] >= 0) & (ids[j] >= 0)
            terms.extend(zip(ids[i[use]], ids[j[use]], block[i[use], j[use]], strict=True))
        self.spring = sparse(terms, count)
        self.loads = {k: self.load(a) for k, a in m.study.actions.items()}

    def apply(self, q, linear=False):
        if not len(self.info):
            return self.simple @ q, self.simple
        z = (self.map @ q).reshape(-1, 23)
        with jax.enable_x64():
            raw, J = _maps(np.zeros_like(z) if linear else z, self.info)
        D = self.simple + self.take.T @ blockdiag(np.asarray(J)) @ self.map
        if linear:
            return D @ q, D
        return self.simple @ q + self.take.T @ np.asarray(raw).ravel(), D

    def second(self, q, f):
        if not len(self.info):
            return csr_matrix((len(q), len(q)))
        with jax.enable_x64():
            h = _second((self.map @ q).reshape(-1, 23), self.info, (self.take @ f).reshape(-1, 12))
        return self.map.T @ blockdiag(np.asarray(h)) @ self.map

    def load(self, action):
        ring = self.lines[action.at]
        r = self.m.radius[action.at]
        scale = {"per_length": r, "total": 1 / (action.span * action.count), "per_radian": 1.0}[
            action.measure
        ]
        x, w = np.polynomial.legendre.leggauss(10 + action.order)
        vector = np.zeros(self.size + 1)
        for j in range(len(ring)):
            a, b = self.m.theta[j : j + 2]
            if not inside(action, (a + b) / 2):
                continue
            t = a + (x + 1) * (b - a) / 2
            weight = w * (b - a) / 2 * scale * np.cos(action.order * t - action.phase)
            h = hoop(a, b, t)[0]
            force = frame(t).transpose(0, 2, 1) @ action.components[:3]
            pair = ring[[j, (j + 1) % len(ring)]]
            np.add.at(vector, pair[:, :6].ravel(), ((h.T * weight) @ force).ravel())
            np.add.at(vector, pair[:, 6:].ravel(), h.T @ weight * action.components[3])
        held = self.m.study.supports.get(action.at, "free")
        if held == "clamped" or (held == "fixed" and any(action.components[:3])):
            raise ValueError("Apply loads to a free coordinate.")
        return vector[:-1]
