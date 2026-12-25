"""Sparse assembly of the existing Kirchhoff–Love energy on a fitted angular mesh."""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from tensyl.shells.element.kernel import energy_density
from tensyl.shells.element.kinematics import measures
from tensyl.shells.system.spans import scatter

from .basis import frame, interpolation
from .junctions import Coordinates, matrix


def _point(q, reference, abd, offset, pressure):
    return energy_density(q.reshape(6, 3), reference, abd, offset, pressure)


def _response(*args):
    return jax.grad(_point)(*args), jax.hessian(_point)(*args)


_law = jax.jit(jax.vmap(_response))


def _strain(q, r):
    return jax.jvp(lambda x: measures(x, r, xp=jnp)[0], (jnp.zeros_like(q),), (q,))[1]


_linear = jax.jit(jax.vmap(_strain))


def scale(K):
    return 1 / np.sqrt(np.maximum(abs(K.diagonal()), 1e-22))


def step(K, r):
    s = scale(K)
    try:
        lu = splu((diags(s) @ K @ diags(s)).tocsc())
    except RuntimeError as exc:
        raise ArithmeticError("Singular physical tangent. Check restraints and cut edges.") from exc
    if min(abs(lu.U.diagonal())) < 1e-14:
        raise ArithmeticError("Ill-conditioned shell. Check rigid motions and cut edges.")
    return s * lu.solve(-s * r)


class Engine:
    def __init__(self, m):
        self.model = m
        self.coordinates = Coordinates(m)
        self.indices = (m.connectivity[:, :, None] * 12 + np.arange(12)).reshape(-1, 48)
        self.B = interpolation(m)

    def control(self, actions, pressures, thermal):
        m = self.model
        self.section = m.sections.prepare(thermal.values)
        self.pressure = np.zeros(len(m.u))
        for name, value in pressures.items():
            for part, sign in m.faces[name].items():
                self.pressure[m.owners == part] += value * sign
        self.applied = np.zeros(self.coordinates.size)
        self.surface = np.zeros((len(m.u), 3))
        for name, value in actions.items():
            if name in self.coordinates.loads:
                self.applied += value * self.coordinates.loads[name]
                continue
            a = m.study.surface_loads[name]
            mask = m.owners == a.part
            if a.kind == "normal_pressure":
                self.surface[mask, :2] += value * a.value * m.reference[mask, 2:0:-1] * [-1, 1]
            else:
                if not np.isfinite(self.section.density[mask]).all():
                    raise ValueError("Specify the density on every accelerated wall.")
                self.surface[mask, 0] -= value * a.value * self.section.density[mask]

    def evaluate(self, q, linear=False):
        m = self.model
        c = self.coordinates
        raw, D = c.apply(q, linear)
        fields = np.einsum("pij,pj->pi", self.B, raw[self.indices[m.cell]])
        local = np.zeros((len(m.cells), 48))
        blocks = np.zeros((len(m.cells), 48, 48))
        section = self.section
        with jax.enable_x64():
            for start in range(0, len(fields), 1024):
                s = slice(start, start + 1024)
                phi = self.B[s]
                f, K = _law(
                    np.zeros_like(fields[s]) if linear else fields[s],
                    m.reference[s],
                    section.abd[s],
                    section.offset[s] * float(not linear),
                    self.pressure[s] * float(not linear),
                )
                if linear and (self.pressure[s].any() or section.offset[s].any()):
                    with_pressure, _ = _law(
                        np.zeros_like(fields[s]),
                        m.reference[s],
                        section.abd[s],
                        section.offset[s],
                        self.pressure[s],
                    )
                    f = with_pressure
                g = np.array(f, copy=True)
                g[:, :3] -= self.surface[s]
                if linear:
                    g = g + np.einsum("pij,pj->pi", np.asarray(K), fields[s])
                virtual = phi.swapaxes(1, 2) * m.weight[s, None, None]
                np.add.at(local, m.cell[s], np.einsum("pij,pj->pi", virtual, g))
                np.add.at(blocks, m.cell[s], virtual @ np.asarray(K) @ phi)
        force = np.zeros_like(raw)
        np.add.at(force, self.indices, local)
        A = scatter(self.indices, blocks, len(raw))
        tangent = D.T @ A @ D + c.spring
        if not linear:
            tangent += c.second(q, force)
        residual = D.T @ force + c.spring @ q - self.applied
        if not np.isfinite(residual).all() or not np.isfinite(tangent.data).all():
            raise ArithmeticError("Singular or inverted surface.")
        self.raw, self.fields, self.force = raw, fields.reshape(-1, 6, 3), force
        return residual, ((tangent + tangent.T) * 0.5).tocsc()

    def equilibrium(self, initial, linear):
        q = initial.copy() if not linear else np.zeros_like(initial)
        norm = None
        for _ in range(26):
            residual, K = self.evaluate(q, linear)
            if norm is None:
                norm = max(1.0, np.linalg.norm(residual), np.linalg.norm(self.applied))
            error = float(np.linalg.norm(residual) / norm)
            if error <= self.model.study.tolerance:
                if not np.any(q):
                    # Zero load can balance on a completely free mechanism.
                    step(K, residual)
                return q, K, error
            increment = step(K, residual)
            if linear:
                q += increment
                continue
            for k in range(10):
                trial = q + increment * 2 ** (-k)
                r, _ = self.evaluate(trial)
                if np.linalg.norm(r) < np.linalg.norm(residual):
                    q = trial
                    break
            else:
                raise ArithmeticError("Newton residual did not decrease.")
        raise ArithmeticError("Newton iteration limit.")

    def strains(self, linear):
        if not linear:
            return measures(self.fields, self.model.reference)[0]
        with jax.enable_x64():
            return np.asarray(_linear(self.fields, self.model.reference))

    def probes(self):
        m = self.model
        result = {}
        for key, side in m.study.probes.items():
            indices = [(j, node) for (k, i, j), node in m.nodes.items() if (k, i) == m.sides[side]]
            result[key] = [
                dict(
                    theta=float(m.theta[j]),
                    displacement=(frame(m.theta[j]) @ self.raw.reshape(-1, 12)[node, :3]).tolist(),
                )
                for j, node in sorted(indices)
            ]
        return result

    def reactions(self):
        m = self.model
        forces = self.force.reshape(-1, 12)
        result = {}
        for name, hold in m.study.supports.items():
            if hold == "free":
                continue
            sides = {m.sides[s] for s in m.rings[name]}
            nodes = [node for (k, i, _), node in m.nodes.items() if (k, i) in sides]
            result[name] = forces[nodes, :3].sum(axis=0).tolist()
        return result

    def connections(self, q):
        m = self.model
        c = self.coordinates
        out = {}
        raw = self.raw.reshape(-1, 12)
        force = self.force.reshape(-1, 12)
        azimuth = [k[2] for k in m.nodes]
        for joint in m.study.rings.values():
            for side in joint.sides[1:]:
                edges = m.edges[m.sides[side]]
                anchor = m.edges[m.sides[joint.sides[0]]]
                arc = c.arcs[side]
                segments = []
                for j, (label, law) in arc.items():
                    if law is not None and law.kind == "free":
                        continue
                    if segments and segments[-1][0] == label and segments[-1][1][-1] + 1 == j:
                        segments[-1][1].append(j)
                    else:
                        segments.append((label, [j]))
                if (
                    len(segments) > 1
                    and segments[0][0] == segments[-1][0]
                    and segments[0][1][0] == 0
                    and segments[-1][1][-1] == len(m.theta) - 2
                ):
                    segments[0][1][:0] = segments.pop()[1]
                # Rigid virtual translations give the resultant. At a shared
                # endpoint split the nodal action equally between incident arcs.
                groups = [sorted(set(k for j in js for k in edges[j])) for _, js in segments]
                counts = np.bincount([k for nodes in groups for k in nodes])
                resultant = []
                for (label, _), nodes in zip(segments, groups, strict=True):
                    F = np.zeros(3)
                    M = np.zeros(3)
                    for node in nodes:
                        j = azimuth[node]
                        R = frame(m.theta[j])
                        f = force[node].reshape(4, 3) / counts[node]
                        F += f[0]
                        g = m.geometry(side)
                        axes = np.array(
                            [
                                g.radius * R[1],
                                g.radius * R[2],
                                g.tangent @ R[:2],
                                g.tangent[1] * R[2],
                            ]
                        )
                        M += np.cross(axes, f).sum(axis=0)
                    resultant.append(dict(arc=label, force=(-F).tolist(), moment=(-M).tolist()))
                samples = []
                for j, nodes in edges.items():
                    label, law = arc.get(j, ("gap", None))
                    v = raw[nodes[0], :3] - raw[anchor[j][0], :3]
                    kind = law.kind if law else "tied" if j in arc else "free"
                    slip = None
                    traction = None
                    if kind == "free":
                        traction = [0.0] * 4
                    else:
                        ids = c.raw[side][j][1][:4]
                        d = np.where(ids < 0, 0.0, q[ids])
                        slip = d.tolist()
                        if kind == "elastic":
                            traction = (matrix(law) @ d).tolist()
                    samples.append(
                        dict(
                            theta=float(m.theta[j]),
                            arc=label,
                            kind=kind,
                            slip=slip,
                            traction=traction,
                            relative=(frame(m.theta[j]) @ v).tolist(),
                        )
                    )
                out[side] = dict(arcs=resultant, samples=samples)
        return out
