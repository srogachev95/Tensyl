"""Matrix-free angular tangent products with a bounded, equilibrium-local cache.

Over each sector store meridional stiffnesses conjugate to q, q_theta,
q_thetatheta. Applying this operator to a perturbation still evaluates that
perturbation over its entire angular domain, including every phase.
"""

from __future__ import annotations

from dataclasses import dataclass

import jax
import jax.numpy as jnp
import numpy as np

from tensyl.shells.element import _harmonics

# Cap the *retained blocks* per equilibrium, independent of DOF count.
# The eigensolver, JAX workspaces and prepared mesh need additional memory.
_MAX_BYTES = 128 * 1024**2


def _integrate(H, shape, weights, phi):
    blocks = {}
    for i, j, v in _harmonics.blocks(H, shape, weights, phi):
        blocks[i, j] = v
        if i != j:
            blocks[j, i] = v.swapaxes(-1, -2)
    rows = [jnp.concatenate([blocks[i, j] for j in range(3)], axis=-1) for i in range(3)]
    return jnp.concatenate(rows, axis=-2).reshape(-1, 36, 36)


def _cache(q, shape, ref, weights, abd, offset, p, phi):
    h = _harmonics.hessian(q, shape, ref, abd, offset, p, phi)
    return _integrate(h, shape, weights, phi)


def _kernels(function):
    return (
        jax.jit(jax.vmap(function, in_axes=(0, 0, 0, 0, 0, 0, 0, None))),
        jax.jit(jax.vmap(function)),
    )


_build = _kernels(_cache)


@jax.jit
def _apply(v, H, phi):
    # The same physical Hessian acts on all sectors. Treat them as
    # multiple right-hand sides of each local 36 by 36 product.
    copies, rows, derivatives, width = phi.shape[-4:]
    basis = phi.reshape(*phi.shape[:-4], copies * rows * derivatives, width)
    field = basis @ v.reshape(-1, 12, width).swapaxes(1, 2)
    field = field.reshape(len(v), copies, rows, 36).transpose(0, 2, 3, 1)
    work = (H @ field).transpose(0, 1, 3, 2).reshape(len(v), rows, copies, derivatives, 12)
    return jnp.einsum("...asdi,...sadw->...iw", work, phi).reshape(v.shape)


def _size(args, copies):
    phi = args[-1]
    if phi.shape[-3] % copies:
        copies = 1
    rows = phi.shape[-3] // copies
    elements, points = args[0].shape[:2]
    return elements * rows * (points if phi.ndim == 5 else 1) * 36**2 * 8


@dataclass(slots=True)
class Term:
    H: jax.Array
    basis: np.ndarray

    def product(self, direction):
        with jax.enable_x64():
            return np.asarray(_apply(direction, self.H, self.basis))


def _term(local, args, copies, kernels=_build):
    shape, ref, weights, abd, offset, p, phi = args
    if phi.shape[-3] % copies:
        copies = 1
    rows = phi.shape[-3] // copies
    variable = phi.ndim == 5
    basis = phi.reshape(*phi.shape[:-3], copies, rows, *phi.shape[-2:])
    if variable:
        basis = basis.swapaxes(1, 2).reshape(len(shape), copies, -1, *phi.shape[-2:])
    # Uniform weights integrate an angular mean. Land weights
    # already include the fraction of a revolution in each copy.
    weights = weights[..., :rows] if weights.ndim == 3 else weights / copies
    with jax.enable_x64():
        H = kernels[variable](local, shape, ref, weights, abd, offset, p, phi[..., :rows, :, :])
    return Term(H, basis)


@dataclass(slots=True)
class Action:
    main: Term
    strips: tuple[tuple[slice, Term], ...]

    @property
    def nbytes(self):
        return self.main.H.nbytes + sum(strip.H.nbytes for _, strip in self.strips)

    def product(self, direction):
        out = self.main.product(direction)
        if self.strips:
            out = out.copy()
            for span, term in self.strips:
                out[span] += term.product(direction[span])
        return out


def prepare(projection, local, args, temperature, copies, kernels=_build):
    """Return None when directional differentiation needs less retained storage."""
    main = (*projection.args(args), projection.phi)
    strips = [(strip.indices, strip.args(temperature)) for strip in projection.strips]
    size = _size(main, copies) + sum(_size(data, copies) for _, data in strips)
    if size > _MAX_BYTES:
        return None
    return Action(
        _term(local, main, copies, kernels),
        tuple((s, _term(local[s], data, copies, kernels)) for s, data in strips),
    )


def elastic_strips(projection, local, *, copies=1, used=0):
    """Preintegrate the linear land contrast in the remaining local cache."""
    terms = []
    for strip in projection.strips:
        span = strip.indices
        args = strip.args(0.0)
        used += _size(args, copies)
        cache = _term(np.zeros_like(local[span]), args, copies) if used <= _MAX_BYTES else None
        terms.append((span, args, cache))
    return terms


def elastic_action(terms, direction):
    """Work of the linear contrast alone. Add the uniform response once outside."""
    force = np.zeros_like(direction)
    for span, args, cache in terms:
        v = direction[span]
        force[span] += cache.product(v) if cache else _harmonics.product(np.zeros_like(v), v, *args)
    return force


def tangent_action(raw, joint, force, cache, projection, local, args, temperature):
    """Consistent constrained action for a Newton direction or a stability vector."""
    direction = joint.direct(raw) if joint else raw
    if cache is not None:
        result = cache.product(direction)
    else:
        result = projection.product(local, direction, args, temperature)
    if joint:
        result = joint.adjoint(result, base_force=force, direction=raw)
    return result
