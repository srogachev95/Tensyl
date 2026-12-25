"""Nonlinear endpoint coordinates for branched Fourier chains.

Use a common orthonormal triad for each ring. Its third vector follows the
current hoop. Its spin about that vector is an independent rotation. Each
branch retains independent stretch and shear slopes. See branched-shells.md.
"""

from __future__ import annotations

from dataclasses import replace

import jax
import jax.numpy as jnp
import numpy as np
from scipy.sparse import coo_matrix

from tensyl.shells.drawing.assembly import Drawing
from tensyl.shells.drawing.loads import Edge
from tensyl.shells.drawing.topology import DIRECTIONS, Attachment
from tensyl.shells.element.mesh import discretize
from tensyl.shells.system.spans import Partition, scatter


def endpoint_motion(z, info):
    # Rotating cylindrical components (x,r,theta). Align e_theta to the
    # deformed hoop by the shortest rotation, then turn about that hoop.
    R, offset, tx, tr = info
    x, r, h, w, dx, dr, dh, b, e, g, xt, rt, ht = z
    t = jnp.array([xt, rt - h, R + r + ht])
    a, c, d = t / jnp.linalg.norm(t)
    inv = 1 / (1 + d)
    u = jnp.array([1 - a * a * inv, -a * c * inv, -a])
    v = jnp.array([-a * c * inv, 1 - c * c * inv, -c])
    hoop = jnp.array([a, c, d])
    axial = jnp.cos(w) * u + jnp.sin(w) * v
    radial = -jnp.sin(w) * u + jnp.cos(w) * v
    pos = z[:3] + dx * axial + (offset + dr) * radial + dh * hoop - jnp.array([0.0, offset, 0.0])
    s = jnp.sin(w + b)
    f = jnp.cos(w + b)
    tangent = (tx * f - tr * s) * u + (tr * f + tx * s) * v
    # g is the component along the current hoop. e is the stretch in
    # the perpendicular meridian. Rigid-body rotations preserve both.
    j, k, angular = (1 + e) * tangent + g * hoop
    return jnp.array(
        [
            pos[0],
            tx * (j - tx) + tr * (k - tr),
            pos[1],
            tx * (k - tr) - tr * (j - tx),
            pos[2],
            angular,
        ]
    )


def _mapping(z, info):
    return endpoint_motion(z, info), jax.jacfwd(endpoint_motion)(z, info)


def _virtual(z, info, action):
    return jnp.dot(endpoint_motion(z, info), action)


_maps = jax.jit(jax.vmap(_mapping))
_second = jax.jit(jax.vmap(jax.hessian(_virtual)))


def _mesh(assembly, quadrature):
    meshes = [
        discretize(Drawing({key: shell}), quadrature) for key, shell in assembly.parts.items()
    ]
    keys = ("shape", "weights", "reference", "abd", "thermal")
    arrays = {k: np.concatenate([getattr(m, k) for m in meshes]) for k in keys}
    nodes = []
    locations = []
    slices = {}
    poles = []
    bound = {}
    inner = []
    first = 0
    count = 0
    for (name, shell), m in zip(assembly.parts.items(), meshes, strict=True):
        data = m.nodes.copy()
        data[:, 0] += assembly._origins[name]
        nodes.append(data)
        locations.append(m.indices + first)
        slices[name] = slice(count, count + shell.elements)
        count += shell.elements
        inside = np.ones(m.size, dtype=bool)
        for side, k in (("start", 0), ("end", shell.elements)):
            if data[k, 1] == 0:
                poles.append((first + 6 * k, data[k, 3]))
            else:
                bound[name + "." + side] = first + 6 * k
                inside[6 * k : 6 * k + 6] = False
        inner.append(first + np.flatnonzero(inside))
        first += m.size
    mesh = replace(
        meshes[0],
        assembly=assembly,
        **arrays,
        indices=np.concatenate(locations),
        spans=slices,
        nodes=np.concatenate(nodes),
        translations=np.arange(first).reshape(-1, 6)[:, ::2],
        azimuthal=np.tile([False] * 4 + [True] * 2, first // 6),
        has_thermal=all(m.has_thermal for m in meshes),
    )
    return mesh, inner, poles, bound


def support_directions(edge: Edge | Attachment) -> np.ndarray:
    """Include finite foundation stiffness. Inter-branch springs move with the ring."""
    if isinstance(edge, Edge):
        return np.array([getattr(edge, d) for d in DIRECTIONS])
    held = edge.rigid | (edge.stiffness.diagonal() > 0)
    for _, arc in edge.arcs:
        held |= support_directions(arc)
    return held


class Coordinates:
    """Compile physical coordinates once, without merging branch derivative slots."""

    def __init__(self, assembly, quadrature, supports):
        self.mesh, inside, poles, bound = _mesh(assembly, quadrature)
        self.inside = []
        k = 0
        for group in inside:
            self.inside.append(np.arange(k, k + len(group)))
            k += len(group)
        self.raw = np.concatenate(inside)
        self._restrictions = {}
        self.poles = [(int(np.flatnonzero(self.raw == i)[0]), s) for i, s in poles]
        layout = assembly.layout
        self.rings = {}
        self.names = []
        self.fixed = []
        self.laws = []
        self.info = []
        self.rows = []
        self.ends = []
        self.springs = []
        self.pads = []
        self.pad_names = []

        def spring(ids, radius, law, owner):
            if law.arcs:
                for name, arc in law.intervals(radius):
                    spring(ids, radius, arc, f"{owner}/{name}")
            elif law.pattern is None:
                self.springs.append((ids, radius * law.stiffness))
            else:
                law.pattern.aperture(radius)
                self.pads.append((ids, radius, law))
                self.pad_names.append(owner)

        self.boundary = k
        self.anchors = []
        self.held = {}
        self.frozen = False
        for name, ring in layout.rings.items():
            ids = k + np.arange(4)
            k += 4
            self.rings[name] = ids
            edge = supports.get(name, Edge())
            if isinstance(edge, Edge):
                held = np.array([getattr(edge, d) for d in DIRECTIONS])
            elif isinstance(edge, Attachment):
                held = edge.rigid
                spring(ids, ring.radius, edge, name)
            else:
                raise TypeError(f"Supply Edge or Attachment for {name}.")
            self.fixed.extend(ids[held])
            self.held[name] = support_directions(edge)
            self.anchors.append((layout.points[ring.ends[0]][0], ring.radius, name, ids))
            for end in ring.ends:
                law = ring.attachments.get(end, Attachment())
                j = bound[end]
                _, r, tx, tr = self.mesh.nodes[j // 6]
                self.names.append((name, end))
                self.rows.append(np.r_[ids, k + np.arange(6)])
                self.ends.append(j + np.arange(6))
                self.info.append([ring.radius, r - ring.radius, tx, tr])
                self.fixed.extend((k + np.arange(4))[law.rigid])
                spring(k + np.arange(4), ring.radius, law, f"{name}/{end}")
                self.laws.append(law)
                k += 6
        self.info = np.asarray(self.info).reshape(-1, 4)
        self.rows = np.array(self.rows, int).reshape(-1, 10)
        self.ends = np.array(self.ends, int).reshape(-1, 6)
        self.size = k
        self.spring = scatter(
            np.array([i for i, _ in self.springs], int).reshape(-1, 4),
            np.array([m for _, m in self.springs]).reshape(-1, 4, 4),
            k,
        )

    def metric(self, width: int) -> np.ndarray:
        """Convert rotations and displacement slopes to length at the drawing scale."""
        length = max(self.mesh.assembly.length, float(self.mesh.nodes[:, 1].max()))
        scale = np.ones(self.size)
        scale[: self.boundary][self.raw % 2 == 1] = length
        scale[np.asarray(self.rows)[:, [3, 7, 8, 9]]] = length
        return np.repeat(scale, width)

    def gauges(self, n: int, planar=()) -> tuple[int, ...]:
        """Choose a frame only for whole-body motions left free by the supports."""
        if self.frozen or n > 1:
            return ()
        if not self.anchors:
            # A single pole-to-pole shell has no attachment ring.
            if n:
                return tuple(j + 2 for j, _ in self.poles)
            node = int(np.argmax(self.mesh.nodes[:, 1]))
            return (0, 6 * node + 4)
        _, _, _, anchor = max(self.anchors, key=lambda item: item[1])
        axial, _, spin, rotation = np.any(list(self.held.values()), axis=0)
        if n == 0:
            return tuple(int(anchor[i]) for i, held in [(0, axial), (2, spin)] if not held)
        pins = {x for x, _, name, _ in self.anchors if self.held[name][1:3].any()}
        free = []
        if not pins:
            free.append(int(anchor[1]))
        if not (axial or rotation or planar or len(pins) >= 2):
            free.append(int(anchor[3]))
        return tuple(free)

    def check_tilt(self, planar, loads) -> None:
        if any(a.axial for a in loads) and any(
            ids[3] in self.gauges(1, planar) for ids in self.rings.values()
        ):
            raise ValueError(
                "Order 1 under axial force needs a tilt restraint or two lateral supports."
            )

    def restriction(self, orders, planar=(), *, modal=False, gauges=True):
        # n >= 3 shares the same regularity constraints at a pole.
        key = tuple(min(n, 3) for n in orders), tuple(planar), modal, gauges, self.frozen
        if key in self._restrictions:
            return self._restrictions[key]
        width = 1 if modal else 2 * len(orders) - 1
        mask = np.ones((self.size, width), bool)
        mask[self.fixed, :] = False
        ties = []
        for i, n in enumerate(orders):
            cols = [0] if n == 0 or modal else [2 * i - 1, 2 * i]
            if gauges:
                mask[np.ix_(list(self.gauges(n, planar)), cols)] = False
            if n:
                for name in planar:
                    mask[self.rings[name][0], cols] = False
            for j, tr in self.poles:
                fixed = {0: [2, 3, 4], 1: [0, 1, 4, 5], 2: [0, 2, 3, 4, 5]}.get(n, list(range(6)))
                mask[np.ix_(j + np.array(fixed), cols)] = False
                if n in (1, 2):
                    keep, remove, d = (2, 4, 1.0) if n == 1 else (1, 5, tr)
                    if not mask[j + keep, cols[0]]:
                        continue
                    if modal:
                        ties.append((j + remove, j + keep, 1j * d))
                    else:
                        a, b = cols
                        ties.extend(
                            [
                                ((j + remove) * width + a, (j + keep) * width + b, d),
                                ((j + remove) * width + b, (j + keep) * width + a, -d),
                            ]
                        )
        free = np.flatnonzero(mask.ravel())
        idx = np.full(mask.size, -1)
        idx[free] = np.arange(len(free))
        rows = list(free)
        cols = list(range(len(free)))
        data: list = [1.0] * len(free)
        for row, col, v in ties:
            rows.append(row)
            cols.append(idx[col])
            data.append(v)
        T = coo_matrix((data, (rows, cols)), shape=(mask.size, len(free))).tocsc()

        def group(g):
            subset = idx.reshape(self.size, width)[g].ravel()
            return subset[subset >= 0]

        partition = Partition(
            tuple(group(g) for g in self.inside), group(slice(self.boundary, None))
        )
        self._restrictions[key] = T, partition
        return T, partition

    def map(self, q, phi, linear=False, *, project=None):
        return Mapping(self, q, phi, linear, project)


class Mapping:
    """Project nonlinear traces, then differentiate the same projection twice."""

    def __init__(self, c, q, phi, linear, project):
        self.c = c
        self.phi = phi
        self.linear = linear
        w = phi.shape[-1]
        raw = np.zeros((c.mesh.size, w))
        raw[c.raw] = q[: c.boundary]
        z = np.concatenate([q[c.rows] @ phi[:, 0].T, q[c.rows[:, :3]] @ phi[:, 1].T], axis=1)
        self.z = z.transpose(0, 2, 1).copy()
        self.info = np.repeat(c.info, len(phi), axis=0)
        if not np.all(self.z[..., 1] + self.z[..., 12] + c.info[:, 0, None] > 0):
            raise ArithmeticError("Inverted attachment ring.")
        with jax.enable_x64():
            f, J = _maps(self.z.reshape(-1, 13), self.info)
        self.jac = np.asarray(J).reshape(len(c.rows), len(phi), 6, 13)
        if project is None:
            project = phi[:, 0].copy() / len(phi)
            project[:, 1:] *= 2
        self.project = project
        phys = np.asarray(f).reshape(len(c.rows), len(phi), 6)
        if linear:
            phys = np.einsum("naij,naj->nai", self.jac, self.z)
        raw[c.ends] = np.einsum("nai,ak->nik", phys, self.project)
        self.raw = raw
        self.local = raw[c.mesh.indices]

    def derivative(self, n=None):
        c = self.c
        if n is not None:
            D = self.jac[:, 0, :, :10].astype(complex)
            D[:, :, :3] += 1j * n * self.jac[:, 0, :, 10:]
            return self._sparse(D, 1)
        w = self.phi.shape[-1]
        # Each coordinate enters through its value, and the first three
        # also through an angular derivative. Contract the small physical
        # blocks against the angular products before assembling the ring.
        D = self._integrate(self.jac[..., :10], self.project, self.phi[:, 0])
        D[:, :, :, :3] += self._integrate(self.jac[..., 10:], self.project, self.phi[:, 1])
        return self._sparse(D.reshape(len(c.rows), 6 * w, 10 * w), w)

    @staticmethod
    def _integrate(h, left, right):
        n, a, i, j = h.shape
        gram = (left[:, :, None] * right[:, None, :]).reshape(a, -1)
        result = h.transpose(0, 2, 3, 1).reshape(-1, a) @ gram
        return result.reshape(n, i, j, left.shape[1], right.shape[1]).swapaxes(2, 3)

    def _sparse(self, D, w):
        c = self.c
        i, j = np.nonzero(np.ones(D.shape[1:], bool))
        rows = (c.ends[:, :, None] * w + np.arange(w)).reshape(len(D), 6 * w)
        cols = (c.rows[:, :, None] * w + np.arange(w)).reshape(len(D), 10 * w)
        row = np.r_[(c.raw[:, None] * w + np.arange(w)).ravel(), rows[:, i].ravel()]
        col = np.r_[np.arange(c.boundary * w), cols[:, j].ravel()]
        v = np.r_[np.ones(c.boundary * w), D.ravel()]
        m = coo_matrix((v, (row, col)), shape=(c.mesh.size * w, c.size * w)).tocsc()
        m.eliminate_zeros()
        return m

    def curvature(self, force):
        # Project endpoint virtual work to physical angles before differentiating.
        acts = np.einsum("nik,ak->nai", force[self.c.ends], self.project)
        with jax.enable_x64():
            return np.asarray(
                _second(self.z.reshape(-1, 13), self.info, acts.reshape(-1, 6))
            ).reshape(*self.z.shape[:2], 13, 13)

    def second(self, H, n=None):
        c = self.c
        if n is not None:
            B = np.eye(13, 10, dtype=complex)
            B[10:, :3] = 1j * n * np.eye(3)
            return scatter(c.rows, B.conj().T @ H[:, 0] @ B, c.size)
        w = self.phi.shape[-1]
        p, d = self.phi[:, 0], self.phi[:, 1]
        blocks = self._integrate(H[..., :10, :10], p, p)
        mixed = self._integrate(H[..., :10, 10:], p, d)
        blocks[:, :, :, :3] += mixed
        blocks[:, :3] += mixed.transpose(0, 3, 4, 1, 2)
        blocks[:, :3, :, :3] += self._integrate(H[..., 10:, 10:], d, d)
        blocks = blocks.reshape(len(c.rows), 10 * w, 10 * w)
        idx = (c.rows[:, :, None] * w + np.arange(w)).reshape(len(c.rows), 10 * w)
        return scatter(idx, blocks, c.size * w)
