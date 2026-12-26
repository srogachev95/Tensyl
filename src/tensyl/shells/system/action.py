"""Matrix-free angular tangent products with a bounded, equilibrium-local cache.

Over each sector store meridional stiffnesses conjugate to q, q_theta,
q_thetatheta. Applying this operator to a perturbation still evaluates that
perturbation over its entire angular domain, including every phase.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numba import prange

from tensyl.core.compiled import jit, parallel
from tensyl.shells.element import harmonics
from tensyl.shells.element.kinematics import measures
from tensyl.shells.system import families

# Cap the *retained blocks* per equilibrium, independent of DOF count.
# The eigensolver, its bands and the prepared mesh need additional memory.
_MAX_BYTES = 128 * 1024**2
_CHUNK_BYTES = 16 * 1024**2


@jit
def _element_product(v, H, phi, out):
    copies, rows, _, w = phi.shape
    field = np.empty(36)
    product = np.empty(36)
    for c in range(copies):
        for r in range(rows):
            for a in range(3):
                for i in range(12):
                    total = 0.0
                    for k in range(w):
                        total += phi[c, r, a, k] * v[i * w + k]
                    field[a * 12 + i] = total
            for i in range(36):
                total = 0.0
                for j in range(36):
                    total += H[r, i, j] * field[j]
                product[i] = total
            for a in range(3):
                for i in range(12):
                    f = product[12 * a + i]
                    for k in range(w):
                        out[i * w + k] += f * phi[c, r, a, k]


@parallel
def _apply(v, H, phi):
    out = np.zeros_like(v)
    for e in prange(len(v)):
        i = 0 if len(phi) == 1 else np.int64(e)
        _element_product(v[e], H[e], phi[i], out[e])
    return out


def _copies(phi, weights, copies):
    # A tapered strip pads the end of each station's whole rule, not
    # each sector separately. Cutting that row into equal parts would
    # pair nonzero basis values with the wrong angles and weights.
    if phi.shape[-3] % copies or (copies > 1 and phi.ndim == 5 and np.any(weights == 0)):
        return 1
    return copies


def _size(args, copies):
    phi = args[-1]
    copies = _copies(phi, args[2], copies)
    rows = phi.shape[-3] // copies
    elements, points = args[0].shape[:2]
    return elements * rows * (points if phi.ndim == 5 else 1) * 36**2 * 8


@dataclass(slots=True)
class Term:
    H: np.ndarray
    basis: np.ndarray

    def product(self, direction):
        basis = self.basis if self.basis.ndim == 5 else self.basis[None]
        if (
            len(basis) not in (1, len(direction))
            or len(direction) != len(self.H)
            or self.H.shape[1] != basis.shape[2]
            or direction.shape[1] != 12 * basis.shape[-1]
        ):
            raise ValueError("Inconsistent angular product dimensions.")
        return _apply(direction, self.H, basis)


def _frozen(local, shape, ref, weights, abd, offset, p, phi):
    """Hold S = ABD e'(0) q - S_thermal fixed in the variation of S.e - p V."""
    dofs = local.reshape(len(local), 12, -1)
    values = np.einsum("eqijv,evk->eqijk", shape, dofs)
    field = harmonics.fields(values[:, :, None], phi, np)
    # The pressure-face offset changes the work of pressure, not the strain.
    eta = measures(1.0e-24j * field, ref[:, :, None, :4])[0].imag / 1.0e-24
    stress = np.einsum("eij,eqaj->eqai", abd, eta) - offset[:, None, None]
    return np.zeros_like(local), shape, ref, weights, np.zeros_like(abd), -stress, p, phi


def _term(local, args, copies, geometric=False):
    shape, ref, weights, abd, offset, p, phi = args
    copies = _copies(phi, weights, copies)
    rows = phi.shape[-3] // copies
    variable = phi.ndim == 5
    basis = phi.reshape(*phi.shape[:-3], copies, rows, *phi.shape[-2:])
    if variable:
        basis = basis.swapaxes(1, 2).reshape(len(shape), copies, -1, *phi.shape[-2:])
    # Uniform weights integrate an angular mean. Land weights
    # already include the fraction of a revolution in each copy.
    weights = weights[..., :rows] if weights.ndim == 3 else weights / copies
    data = (local, shape, ref, weights, abd, offset, p, phi[..., :rows, :, :])
    if geometric:
        if not variable and rows > 6 and not np.any(p):
            H = harmonics.initial_work(local, shape, ref, weights, abd, offset, data[-1])
            return Term(H, basis)
        data = _frozen(*data)
    H = harmonics.meridian_blocks(*data)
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


def prepare(projection, local, args, temperature, copies, *, geometric=False):
    """Return None when retaining all meridian blocks would exceed the cache."""
    main = (*projection.args(args), projection.phi)
    strips = [(strip.indices, strip.args(temperature)) for strip in projection.strips]
    size = _size(main, copies) + sum(_size(data, copies) for _, data in strips)
    if size > _MAX_BYTES:
        return None
    return Action(
        _term(local, main, copies, geometric),
        tuple((s, _term(local[s], data, copies, geometric)) for s, data in strips),
    )


def _slices(local, args):
    """Bound temporary physical Hessians independently of the meridian length."""
    phi = args[-1]
    cost = _size(args, 1) // len(local)
    step = max(1, _CHUNK_BYTES // cost)
    for i in range(0, len(local), step):
        s = slice(i, min(i + step, len(local)))
        yield s, (*(a[s] for a in args[:-1]), phi[s] if phi.ndim == 5 else phi)


def frozen_action(projection, local, direction, args, temperature):
    """Use point products for a linear prestress too large for the cache."""
    out = np.zeros_like(local)

    def add(span, data):
        for s, part in _slices(local[span], data):
            q, *arguments = _frozen(local[span][s], *part)
            out[span][s] += harmonics.product(q, direction[span][s], *arguments)

    add(slice(None), (*projection.args(args), projection.phi))
    for strip in projection.strips:
        add(strip.indices, strip.args(temperature))
    return out


def phase_product(local, direction, args, basis):
    """Stream physical blocks for an uncached nonperiodic perturbation."""
    result = np.empty_like(direction)
    for s, part in _slices(local, args):
        H = _term(local[s], part, 1).H
        phi = _fold(basis[s] if basis.ndim == 6 else basis)
        result[s] = Term(H, phi).product(direction[s])
    return result


def _phases(basis, theta):
    return _fold(basis(theta))


def _fold(phi):
    if phi.ndim == 6:
        phi = phi.swapaxes(1, 2).reshape(len(phi), phi.shape[2], -1, *phi.shape[-2:])
    return phi


def band_terms(projection, local, args, temperature, basis, *, geometric=False, cache=None):
    """Project the current or frozen stiffness onto one family's trial phases."""
    main = (*projection.args(args), projection.phi)
    pieces = [(slice(0, len(local)), main, projection.space.theta, cache.main if cache else None)]
    for i, strip in enumerate(projection.strips):
        kept = cache.strips[i][1] if cache else None
        pieces.append((strip.indices, strip.args(temperature), strip.theta, kept))
    for span, data, theta, kept in pieces:
        if kept is not None:
            yield span, kept.H, _phases(basis, theta)
            continue
        for s, part in _slices(local[span], data):
            indices = slice(span.start + s.start, span.start + s.stop)
            term = _term(local[indices], part, 1, geometric)
            yield indices, term.H, _phases(basis, theta if theta.ndim == 1 else theta[s])


def elastic_terms(projection, args, basis=None, *, acreage=False):
    """Use one meridian integral wherever the angular rule is fixed.

    At zero displacement each physical stiffness is constant around the
    acreage and within a land. The angular weights then belong to the
    products of the trial phases. A taper with moving land edges still
    needs a separate integral at each meridian station.
    """

    def fixed(span, data, rule, weights):
        shape, ref, meridian, abd, offset, p = data
        q = np.zeros((len(shape), 12))
        H = harmonics.meridian_blocks(q, shape, ref, meridian, abd, offset, p, np.ones((1, 3, 1)))
        phi = rule.phi[None] if basis is None else basis(rule.theta)
        return span, H, phi * np.sqrt(weights)[None, :, None, None]

    space = projection.space
    yield fixed(slice(0, len(args[0])), args, space, space.weights)
    if acreage:
        return
    for strip in projection.strips:
        span = strip.indices
        data = strip.args(0.0)
        if strip.theta.ndim == 1:
            weights = strip.weights[0, 0] / strip.meridional[0, 0]
            yield fixed(span, (*data[:2], strip.meridional, *data[3:-1]), strip, weights)
        else:
            if basis is None:
                raise ValueError("A moving strip needs a basis at every meridian station.")
            q = np.zeros((len(strip.shape), 12 * strip.phi.shape[-1]))
            for s, part in _slices(q, data):
                indices = slice(span.start + s.start, span.start + s.stop)
                yield indices, _term(q[s], part, 1).H, _phases(basis, strip.theta[s])


def linear_product(projection, args, direction):
    """Test a sharp cylinder on the requested rule without assembling its stiffness."""
    n = projection.space.width
    out = np.zeros_like(direction)
    for span, H, phases in elastic_terms(projection, args):
        if H.shape[1] != 1 or phases.ndim != 4:
            raise ValueError("The linear strip product requires a fixed angular rule.")
        # The same square root weight multiplies the trial and test fields.
        phi = phases[0].transpose(1, 2, 0)
        q = direction[span].reshape(-1, 12, n)
        field = q[:, None] @ phi
        force = H[:, 0] @ field.reshape(len(q), 36, -1)
        rows = force.reshape(field.shape) @ phi.swapaxes(-1, -2)
        out[span] += rows.sum(axis=1).reshape(len(q), -1)
    return out


def linear_elements(projection, args):
    """Project the elastic stiffness once per fixed strip in a linear preload."""
    space = projection.space
    width = space.width
    blocks = np.zeros((len(args[0]), 12 * width, 12 * width))

    for span, H, phases in elastic_terms(projection, args):
        families.add_elastic(blocks[span], H, phases)
    families.complete(blocks)
    return blocks


def same_rule(a, b):
    """Compare the actual bases and weights, including the strip quadratures."""
    return (
        np.array_equal(a.space.theta, b.space.theta)
        and np.array_equal(a.space.weights, b.space.weights)
        and np.array_equal(a.space.phi, b.space.phi)
        and len(a.strips) == len(b.strips)
        and all(
            x.indices == y.indices
            and np.array_equal(x.theta, y.theta)
            and np.array_equal(x.weights, y.weights)
            and np.array_equal(x.phi, y.phi)
            for x, y in zip(a.strips, b.strips, strict=True)
        )
    )


def bands(
    projection,
    local,
    args,
    temperature,
    reference,
    indices,
    space,
    fixed,
    ties,
    *,
    joint=None,
    force=None,
    cache=None,
    geometric=False,
    acreage=False,
    current_only=False,
    pair=None,
):
    """Build the constrained current and unloaded bands for one cyclic family.

    For a linear prestress use only the geometric part of the current
    stiffness. The unloaded joint has identity first variation, but the
    prestress still does work on the joint's second variation.
    """
    sector = projection.space

    fixed_rules = {}

    def basis(theta):
        # The material and initial-stress bands use the same phase values.
        # A moving edge has a different rule at each station. Stream it.
        if theta.ndim != 1:
            return evaluate(theta)
        key = id(theta)
        if key not in fixed_rules:
            fixed_rules[key] = (theta, evaluate(theta))
        return fixed_rules[key][1]

    def evaluate(theta):
        if space.phase:
            return space.phases(theta, sector.repeat, space.phase)
        if theta is space.theta:
            return space.phi[None]
        return np.expand_dims(space.at(theta), axis=-4)

    weights = None
    if space.phase and joint is not None:
        joint, weights = joint.family(basis(sector.theta), force, sector.weights)
        force = None
    terms = band_terms(
        projection, local, args, temperature, basis, geometric=geometric, cache=cache
    )
    width, columns = space.width, None
    if pair is not None:
        if joint is not None or ties:
            raise ValueError("The paired phase needs an unconstrained interior meridian.")
        width, columns, fixed = pair.width, pair.columns, pair.fixed
        if pair.terms is not None:
            # The physical Hessians are common to all phases. The sector
            # quadratures must come from the current perturbation family.
            terms = ((span, H, basis(theta)[:, keep]) for span, H, theta, keep in pair.terms)
    current = families.assemble(
        terms,
        indices,
        width,
        fixed,
        diagonal=0.0,
        joint=joint,
        force=force,
        weights=weights,
        ties=ties,
        compact=True,
        columns=columns,
    )
    if current_only:
        return current, None
    unloaded = families.assemble(
        elastic_terms(projection, reference, basis, acreage=acreage),
        indices,
        width,
        fixed,
        diagonal=1.0,
        ties=ties,
        compact=True,
        columns=columns,
    )
    return current, unloaded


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
        force[span] += cache.product(v) if cache else harmonics.product(np.zeros_like(v), v, *args)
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
