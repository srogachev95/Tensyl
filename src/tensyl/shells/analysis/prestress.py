"""Proportional linear bifurcation from a frozen state on the reference shell.

For comparison with Thornburgh and Hilburger, NASA/TM-2010-216876,
sections 2 and 6. See the handbook for the precise prestress convention.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from math import ceil, gcd

import numpy as np
from scipy.linalg import get_blas_funcs
from scipy.sparse.linalg import ArpackError, LinearOperator, cg, eigsh

from tensyl.core._validation import positive_number
from tensyl.shells.analysis.accuracy import Convergence
from tensyl.shells.analysis.matrix_free import HarmonicShape, TrialSpace, extremal_vector
from tensyl.shells.drawing.loads import Case
from tensyl.shells.element import harmonics
from tensyl.shells.element.mesh import Mesh
from tensyl.shells.results.evidence import Status
from tensyl.shells.solve.lowest import Lowest, lowest
from tensyl.shells.solve.metric import Metric
from tensyl.shells.solve.spectrum import lower_factor
from tensyl.shells.system import action as tangent_action
from tensyl.shells.system import families, reflection
from tensyl.shells.system.angular import Angular
from tensyl.shells.system.fourier import orders_tuple
from tensyl.wall.state import _readonly

dsbmv = get_blas_funcs("sbmv", dtype=float)


@dataclass(frozen=True, slots=True)
class FamilyEstimate:
    """Rayleigh value and tested lower shift for G v = theta K v."""

    phase: int
    value: float
    bound: float
    residual: float
    factorizations: int
    products: int
    paired: bool = False
    coordinates: int = 0


@dataclass(frozen=True, slots=True, eq=False)
class LinearBuckling(HarmonicShape):
    """Largest reciprocal load from the frozen elastic stability pencil.

    The shape is relative. energy_fractions uses the unloaded uniform
    acreage metric, including when a land changes the elastic stiffness.
    residual is scaled by the larger action or a sampled operator scale.
    The equilibrium error concerns the linear prestress, before scaling.
    A finite bound is a lower bound on minus the reciprocal over all
    tested families. Matrix-free iterations supply no bound.
    """

    orders: tuple[int, ...]
    angles: int
    increment: Case
    reciprocal: float
    sign_resolved: bool
    residual: float
    equilibrium_residual: float
    equilibrium_tolerance: float
    products: int
    energy_fractions: np.ndarray = field(repr=False)
    _amplitude: np.ndarray = field(repr=False)
    _mesh: Mesh = field(repr=False)
    _local: np.ndarray | None = field(repr=False)
    convergence: Convergence | None = None
    _space: Angular | None = field(default=None, repr=False)
    _unresolved_preload: bool = field(default=False, repr=False)
    bound: float | None = None
    families: tuple[FamilyEstimate, ...] = ()

    @property
    def factor_interval(self) -> tuple[float, float] | None:
        """Bracket first loss on this mesh only, if every tested block has a bound."""
        if self.factor is None or self.bound is None or not self.bound < -self.reciprocal:
            return None
        return -1.0 / self.bound, self.factor

    @property
    def status(self) -> Status:
        if self.convergence and not self.convergence.resolved:
            return Status.UNRESOLVED_HARMONICS
        if self._unresolved_preload:
            return Status.UNRESOLVED_EQUILIBRIUM
        balance = self.equilibrium_residual
        if self.convergence and self._space and self._space.knots:
            balance = self.convergence.history[-1]["equilibria"][-1]["balance"]
        if balance > self.equilibrium_tolerance:
            return Status.UNRESOLVED_EQUILIBRIUM
        if not self.sign_resolved:
            return Status.UNRESOLVED_SIGN
        return Status.PREDICTED if self.reciprocal > 0.0 else Status.NO_POSITIVE_MULTIPLIER

    @property
    def factor(self) -> float | None:
        """Proportional factor if the linear field resolves the tested orders."""
        return 1.0 / self.reciprocal if self.status == "predicted" else None


class _Pencil(TrialSpace, LinearOperator):
    """Apply -G and K in unloaded acreage coordinates, including land corrections."""

    def __init__(self, state, orders, angles):
        super().__init__(state, orders, angles)
        LinearOperator.__init__(self, np.dtype(float), (self.metric.size,) * 2)
        self._action = tangent_action.prepare(
            self._projection,
            self.local,
            self.args,
            self._temperature,
            self._copies,
            geometric=True,
        )
        self._corrections = tangent_action.elastic_strips(
            self._projection,
            self.local,
            copies=self._copies,
            used=self._action.nbytes if self._action else 0,
        )

    def elastic(self, x):
        v = x.ravel()
        if not self._corrections:
            return v
        q = self.metric.expand(v)[self._indices].reshape(self.local.shape)
        f = tangent_action.elastic_action(self._corrections, q)
        return v + self.metric.adjoint(self._scatter(f))

    def _matvec(self, x):
        self.products += 1
        q = self.metric.expand(x.ravel())[self._indices].reshape(self.local.shape)
        if self._action:
            y = self._action.product(q)
        else:
            y = tangent_action.frozen_action(
                self._projection, self.local, q, self.args, self._temperature
            )
        if self.joint:
            # At zero the first derivative of compatibility is the
            # identity. Nodal prestress also does work on its Hessian.
            y = self.joint.adjoint(y, base_force=self.raw, direction=q)
        return -self.metric.adjoint(self._scatter(y))


class _Elastic(LinearOperator):
    def __init__(self, shape, product):
        self.product = product
        super().__init__(np.dtype(float), shape)

    def _matvec(self, x):
        return self.product(x)


def _iterate(pencil, start, tolerance, max_iterations):
    # In the acreage coordinates the elastic contrast is local to
    # the lands. Solve the positive mass equation by conjugate gradients.
    elastic = _Elastic(pencil.shape, pencil.elastic)

    def solve(rhs):
        out, info = cg(elastic, rhs, rtol=min(1e-10, 0.01 * tolerance), maxiter=max_iterations)
        if info:
            raise ArithmeticError("Linear buckling elastic solve did not converge.")
        return out

    inverse = _Elastic(pencil.shape, solve)
    try:
        _, vectors = eigsh(
            pencil,
            k=1,
            M=elastic,
            Minv=inverse,
            which="LA",
            v0=start,
            maxiter=max_iterations,
            tol=0.2 * tolerance,
        )
    except ArpackError as exc:
        raise ArithmeticError("Linear buckling iteration did not converge.") from exc
    return vectors[:, 0]


def _check(v, a, b, mu, scale, tol):
    scale = max(np.linalg.norm(a), abs(mu) * np.linalg.norm(b), scale * np.linalg.norm(v))
    error = float(np.linalg.norm(a - mu * b))
    residual = float(error / scale)
    resolved = bool(abs(mu) * np.linalg.norm(b) > max(10 * error, 1e-12 * scale))
    if not np.isfinite(residual) or residual > tol:
        raise ArithmeticError(f"Linear buckling mode residual {residual:.3g} exceeds {tol:g}.")
    return residual, resolved


def _matrix_free(state, orders, angles, tol, max_iterations, limit):
    pencil = _Pencil(state, orders, angles)
    x = np.random.default_rng(1343).standard_normal(pencil.shape[0])
    x /= np.linalg.norm(x)
    # Power samples set an absolute residual scale and detect the
    # unloaded pencil before asking ARPACK for a starting vector.
    u = x
    for _ in range(4):
        y = pencil @ u
        scale = np.linalg.norm(y)
        if not scale > 0.0:
            raise ValueError("Supply a nonzero linear prestress.")
        u = y / scale
    if not pencil._corrections:
        # T^T K T = I, so only the geometric action is needed.
        v = extremal_vector(
            pencil, largest=True, scale=scale, start=x, tolerance=tol, max_iterations=max_iterations
        )
    else:
        v = _iterate(pencil, x, tol, max_iterations)
    a = pencil @ v
    b = pencil.elastic(v)
    mu = float(np.dot(v, a) / np.dot(v, b))
    residual, resolved = _check(v, a, b, mu, scale, tol)
    fractions, amplitude, local = pencil.mode(v)
    return LinearBuckling(
        pencil.orders,
        pencil.angles,
        state.case,
        mu,
        resolved,
        residual,
        pencil.equilibrium_residual,
        limit,
        pencil.products,
        fractions,
        amplitude,
        pencil._mesh,
        local,
        _space=pencil.space,
        _unresolved_preload=bool(
            getattr(state, "convergence", None) and not state.convergence.resolved
        ),
    )


@dataclass(slots=True)
class _Candidate:
    """Keep the winning vector and both actions, but release the bands."""

    space: Angular
    mode: Lowest
    ties: tuple
    a: np.ndarray
    b: np.ndarray
    scale: float
    pair: reflection.Pair | None = None

    def shape(self, state, zero, full, tol):
        metric = (
            zero.metric
            if not self.space.phase
            else Metric(
                state.model.base,
                state.case,
                self.space.orders,
                omit_constant=True,
                space=self.space,
                separate=True,
            )
        )

        def lift(values):
            q = np.zeros(metric.raw)
            q[metric.free] = self.pair.expand(values) if self.pair else values
            return q

        q = lift(self.mode.vector)
        for kept, removed, ratio in self.ties:
            q.flat[removed] = ratio * q.flat[kept]
        v = metric.reduce(q)
        a = metric.adjoint(lift(self.a))
        b = metric.adjoint(lift(self.b))
        residual, resolved = _check(v, a, b, -self.mode.value, self.scale, tol)
        fractions = np.zeros(len(full.orders))
        fractions[np.searchsorted(full.orders, self.space.orders)] = metric.fractions(v)
        amplitude = full.transfer(self.space, q)
        peak = np.max(abs(amplitude[zero._mesh.translations]))
        if not peak:
            raise ArithmeticError("Mode has zero nodal translation. Refine the mesh.")
        amplitude /= peak
        local = None
        if zero.joint:
            # The linearized slope correction is the identity at zero.
            c = amplitude[zero._indices]
            local = harmonics.complex_columns(c)
        return residual, resolved, _readonly(fractions), _readonly(amplitude), local


def _bands(state, zero, space, axis, *, pair=None, terms=None):
    base = state.model.base
    fixed, ties = families.constraints(base, state.case, space, omit_constant=bool(space.phase))
    if axis is not None and space.phase and 2 * space.phase != state.model.repeats:
        pair = reflection.pair(space, axis, base._mesh.size, fixed, ties)
        pair.terms = terms
    reuse = (
        space.released
        and pair is None
        and space is zero.space
        and state.model._linear is not None
        and tangent_action.same_rule(state.model._projection, zero._projection)
    )
    G, K = tangent_action.bands(
        zero._projection,
        zero.local,
        zero.args,
        zero._temperature,
        base._args(state.case, 0.0),
        zero._indices,
        space,
        fixed,
        ties,
        joint=zero.joint,
        force=zero.raw,
        cache=zero._action,
        geometric=True,
        pair=pair,
        current_only=bool(reuse),
    )
    if reuse:
        K = families.compact_elastic(state.model._linear, zero._indices, space.width, fixed, ties)
    return G, K, ties, pair


def _family(space, bands, below, tol, max_iterations, starts):
    G, K, ties, pair = bands
    # Only identical angular spaces share a previous family. The
    # certificate is still checked against the complete new pencil.
    prior = starts.get(space)
    if prior is not None and len(prior.vector) != G.shape[1]:
        prior = None
    scaling = None
    if space.nodal:
        # Closely spaced edges can put many orders of magnitude between
        # the bending work of two unit columns. Apply the same positive
        # congruence to both bands before testing the shifted factors.
        if not np.all(K[0] > 0):
            raise ArithmeticError("The reference stiffness must be positive definite.")
        scaling = 1 / np.sqrt(K[0])
        for j in range(min(len(K), K.shape[1])):
            cols = len(scaling) - j
            weight = scaling[j:] * scaling[:cols]
            G[j, :cols] *= weight
            K[j, :cols] *= weight
        if prior is not None:
            prior = replace(prior, vector=prior.vector / scaling)
    settings = dict(tolerance=min(1e-9, 0.1 * tol), max_iterations=max_iterations)
    if space.released:
        settings["probe"] = True
    if prior is None:
        mode = lowest(G, K, below=below, **settings)
    else:
        try:
            mode = lowest(G, K, below=prior.value, start=prior.vector, **settings)
        except ArithmeticError:
            mode = lowest(G, K, below=below, **settings)
    a = dsbmv(len(G) - 1, -1.0, G, mode.vector, lower=1)
    b = dsbmv(len(K) - 1, 1.0, K, mode.vector, lower=1)
    if scaling is not None:
        mode = replace(mode, vector=mode.vector * scaling)
        a /= scaling
        b /= scaling
    scale = max(abs(mode.value), float(np.max(abs(G[0] / K[0]))))
    return _Candidate(space, mode, ties, a, b, scale, pair)


def _folded(zero, axis):
    """Release the original blocks after accumulating the work on the half sector."""
    if axis is None or zero._action is None:
        return None
    terms = tuple(reflection.folded(zero._projection, zero._action, axis))
    zero._action = None
    return terms


def _parities(state, zero, space, axis, terms):
    """A periodic or alternating phase needs both spectra even with reflection."""
    if axis is None or (space.phase and 2 * space.phase != state.model.repeats):
        return (None,)
    free = zero.metric.free
    if space.phase:
        base = state.model.base
        fixed, ties = families.constraints(base, state.case, space, omit_constant=True)
        if ties:
            raise ValueError("Reflection requires open cuts without pole ties.")
        free = np.ones((base._mesh.size, space.width), dtype=bool)
        free.flat[fixed] = False
    return reflection.halves(space, axis, free, terms=terms)


def _search(state, zero, space, below, tol, max_iterations, starts, axis, terms):
    halves = _parities(state, zero, space, axis, terms)
    if len(halves) == 1:
        bands = _bands(state, zero, space, axis, terms=terms)
        return _family(space, bands, below, tol, max_iterations, starts)
    even = _family(
        space, _bands(state, zero, space, axis, pair=halves[0]), below, tol, max_iterations, {}
    )
    odd_bands = _bands(state, zero, space, axis, pair=halves[1])
    G, K = odd_bands[:2]
    best = even
    bound = even.mode.bound
    scale = even.scale
    factors, products = even.mode.factorizations, even.mode.products
    # If K and K + lambda_even G are positive on the entire odd space,
    # no odd vector can buckle first. A failed factor is inconclusive.
    excluded = False
    if even.mode.value < 0:
        excluded = lower_factor(G, K, -1 / even.mode.value) is not None
        factors += 2
    if excluded:
        scale = max(scale, float(np.max(abs(G[0] / K[0]))))
    else:
        odd = _family(space, odd_bands, even.mode.value, tol, max_iterations, {})
        if odd.mode.value < even.mode.value:
            best = odd
        bound = min(bound, odd.mode.bound)
        scale = max(scale, odd.scale)
        factors += odd.mode.factorizations
        products += odd.mode.products
    mode = replace(
        best.mode,
        vector=best.pair.expand(best.mode.vector),
        bound=bound,
        factorizations=factors,
        products=products,
    )
    return _Candidate(space, mode, (), best.pair.expand(best.a), best.pair.expand(best.b), scale)


def _spaces(state, orders, angles, *, recover=True):
    model = state.model
    harmonics.columns(model.orders, orders)
    # A mean plus local polynomials still needs every phase on the circle.
    repeat = gcd(*orders) or 1
    copies = model.repeats // repeat
    required = max(2 * (orders[-1] + model.orders[-1]) // repeat + 1, model.angles * copies)
    if angles is None:
        angles = required
    if type(angles) is not int or angles < required:
        raise ValueError(f"Use at least {required} angles per perturbation sector.")
    groups = families.split(orders, model.repeats)
    if model.space.knots:
        # A sparse Fourier list can omit an entire phase even though
        # its translated edge functions still belong to the trial space.
        for k in range(1, copies // 2 + 1):
            groups.setdefault(k * repeat, ())
    axis = reflection.axis(model, state.case, state.loads)
    if families.direct_bytes(model, groups, paired=axis is not None) > families.DIRECT_LIMIT:
        return None
    zero = TrialSpace(state, groups.pop(0), ceil(angles / copies), cutoff=orders[-1])
    # A count or a load window needs only the cyclic blocks. Build
    # the full-circle field when a physical mode must be recovered.
    full = model.space.extend(orders, angles, repeat) if recover else None
    if axis is not None:
        reflection.check_preload(zero, axis)
    return zero, full, groups, axis


def _direct(state, spaces, tol, max_iterations, limit, starts):
    zero, full, groups, axis = spaces
    zero._action = tangent_action.prepare(
        zero._projection, zero.local, zero.args, zero._temperature, 1, geometric=True
    )
    terms = _folded(zero, axis)
    winner = _search(state, zero, zero.space, 0.0, tol, max_iterations, starts, axis, terms)
    current = {zero.space: winner.mode}
    bound = winner.mode.bound
    products = winner.mode.products
    below = winner.mode.value
    scale = winner.scale
    for k, group in groups.items():
        space = zero.space.extend(
            (0, *group), zero.angles * state.model.repeats, 1, cutoff=full.cutoff, phase=k
        )
        candidate = _search(state, zero, space, below, tol, max_iterations, starts, axis, terms)
        current[space] = candidate.mode
        below = candidate.mode.value
        bound = min(bound, candidate.mode.bound)
        scale = max(scale, candidate.scale)
        products += candidate.mode.products
        if below < winner.mode.value:
            winner = candidate
    if not scale:
        raise ValueError("Supply a nonzero linear prestress.")
    winner.scale = scale
    residual, resolved, fractions, amplitude, local = winner.shape(state, zero, full, tol)
    balance = zero.equilibrium_residual
    # On a taper the fixed edge functions approximate moving strip ends.
    # Check the transferred physical equilibrium on the full requested
    # basis as well, before exposing a factor.
    if full.knots and any(s.theta.ndim > 1 for s in zero._projection.strips):
        wide = TrialSpace(state, full.orders, full.minimum)
        balance = max(balance, wide.equilibrium_residual)
    result = LinearBuckling(
        full.orders,
        full.minimum,
        state.case,
        -winner.mode.value,
        resolved,
        residual,
        balance,
        limit,
        products,
        fractions,
        amplitude,
        zero._mesh,
        local,
        _space=full,
        _unresolved_preload=bool(state.convergence and not state.convergence.resolved),
        bound=bound,
        families=tuple(
            FamilyEstimate(
                space.phase,
                m.value,
                m.bound,
                m.residual,
                m.factorizations,
                m.products,
                axis is not None and space.phase not in (0, state.model.repeats / 2),
                len(m.vector),
            )
            for space, m in current.items()
        ),
    )
    starts.clear()
    if result.factor is not None:
        starts.update(current)
    return result


def predict(
    state, orders, angles, tolerance, max_iterations, equilibrium_tolerance, *, starts=None
):
    """Solve -G v = mu K v. A positive largest mu gives the first positive factor."""
    if state.geometry != "linear":
        raise ValueError('Use geometry="linear" for a frozen prestress estimate.')
    tol = positive_number(tolerance, name="tolerance")
    limit = positive_number(equilibrium_tolerance, name="equilibrium_tolerance")
    if tol >= 1.0 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Choose tolerance below 1 and a positive integer iteration limit.")
    orders = tuple(sorted(orders_tuple(orders)))
    if state.model.coupled and (state.model.regions or state.model.space.complete_partition):
        spaces = _spaces(state, orders, angles)
        if spaces is not None:
            return _direct(
                state, spaces, tol, max_iterations, limit, {} if starts is None else starts
            )
    return _matrix_free(state, orders, angles, tol, max_iterations, limit)
