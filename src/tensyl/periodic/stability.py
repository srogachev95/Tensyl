"""Direct Bloch stability analysis of a prestressed orthogrid.

See the local stability handbook for the membrane prestress approximation,
restrictions on perturbations and treatment of long waves.
"""

from __future__ import annotations

from collections import OrderedDict
from types import MappingProxyType
from typing import TYPE_CHECKING, Literal

import numpy as np
from numpy.typing import ArrayLike
from scipy import sparse as sp
from scipy.linalg import cholesky, eigh
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh, splu

from tensyl.periodic._orthogrid import OrthogridCell, eliminate
from tensyl.periodic._plates import sym
from tensyl.periodic.phases import LocalBuckling, LocalMode, phase_grid
from tensyl.walls.state import SectionState, _readonly, _real

if TYPE_CHECKING:
    from tensyl.periodic.reduced import RitzSearch
    from tensyl.walls.section import PreparedSection


def geometric(cell: OrthogridCell, eta):
    """Gradient energy of the recovered membrane stress in each plate."""
    q = cell.recovery @ eta
    return sp.block_diag(
        [p.geometric(q[s]) for p, s in zip(cell.plates, cell.sl, strict=True)], format="csc"
    )


class _Inverse(LinearOperator):
    """Solve repeated right hand sides with a single sparse factorization."""

    def __init__(self, factor):
        super().__init__(factor.L.dtype, factor.shape)
        self.factor = factor

    def _matvec(self, x):
        return self.factor.solve(x)


def _factor(A):
    try:
        factor = splu(A)
    except RuntimeError as exc:
        raise ArithmeticError("Singular periodic plate system. Check phase and supports.") from exc
    return _Inverse(factor)


def _eigen(W, A, inverse, count):
    """Largest algebraic reciprocals. Skip the infinite rigid/zero-load spectrum."""
    if count > A.shape[0] - 2:
        raise ValueError("Requested too many modes for this cell.")
    # A deterministic broad-band starting direction keeps repeat analyses comparable.
    rng = np.random.default_rng(4179)
    v = rng.standard_normal(A.shape[0])
    if np.iscomplexobj(A.data):
        v = v + 1j * rng.standard_normal(A.shape[0])
    try:
        values, V = eigsh(W, k=count, M=A, Minv=inverse, which="LA", v0=v, tol=1e-10, maxiter=500)
    except ArpackNoConvergence as exc:
        if A.shape[0] > 1000:
            raise ArithmeticError("Local eigenpairs did not converge at this phase.") from exc
        # A dense generalized solve also handles clustered nearly-zero roots.
        values, V = eigh(
            W.toarray(), A.toarray(), subset_by_index=(A.shape[0] - count, A.shape[0] - 1)
        )
    if not np.isfinite(values).all():
        raise ArithmeticError("Non-finite local eigenvalue.")
    order = np.argsort(values)[::-1]
    return values[order], V[:, order]


class _Phase:
    """Reusable boundary reduction and elastic factor for a fixed preload."""

    def __init__(self, cell, phase, held, G0):
        self.Z = eliminate(cell.constraints(phase, held=held))
        self.ZH = self.Z.conj().T.tocsr()
        self.A = sym(self.ZH @ cell.K @ self.Z)
        if G0 is not None and G0.nnz and np.any(G0.data):
            W = self.project(-G0)
            trial = sym(self.A - W)
            # Flag a loss of definiteness before passing M to ARPACK.
            # A small dense test is faster for near-pure tension, where
            # finding the least negative reciprocal can converge slowly.
            if self.A.shape[0] <= 800:
                try:
                    cholesky((trial - 1e-9 * self.A).toarray(), check_finite=False)
                    unsafe = False
                except np.linalg.LinAlgError:
                    unsafe = True
            else:
                values, _ = _eigen(W, self.A, _factor(self.A), 1)
                unsafe = values[0] >= 1.0 - 1.0e-9
            if unsafe:
                raise ValueError(f"Local preload is unstable or critical at phase {phase}.")
            self.A = trial
        self.inverse = _factor(self.A)

    def project(self, operator):
        return sym(self.ZH @ operator @ self.Z)

    def spectrum(self, G, count):
        W = self.project(-G)
        values, V = _eigen(W, self.A, self.inverse, count)
        return values, V, W

    def lowest(self, G):
        values, V, W = self.spectrum(G, 1)
        if values[0] <= 0.0:
            return np.inf, None, 0.0
        factor = 1.0 / values[0]
        q = V[:, 0]
        Kq = self.A @ q
        residual = np.linalg.norm(Kq - factor * (W @ q)) / np.linalg.norm(Kq)
        if not np.isfinite(residual) or residual > 1e-5:
            raise ArithmeticError(f"Local eigenpair residual {residual:.3g} is too large.")
        return float(factor), self.Z @ q, float(residual)


def _mode(cell, phase, v, residual):
    energy = np.array(
        [
            np.vdot(v[sl], plate.K @ v[sl]).real
            for sl, plate in zip(cell.sl, cell.plates, strict=True)
        ]
    )
    if not np.isfinite(energy).all() or np.sum(energy) <= 0.0:
        raise ArithmeticError("Local mode has no positive elastic energy.")
    labels = ("skin", "stringer", "ring")
    fractions = MappingProxyType(dict(zip(labels, map(float, energy / energy.sum()), strict=True)))
    v = v / v[np.argmax(abs(v))]
    v.setflags(write=False)
    return LocalMode(phase, fractions, residual, cell, v)


class LocalStability:
    """Prepared boundary operators for repeated load directions on one cell.

    Build with section.prepare_local. Phase factorizations are built on
    demand and retained up to cache_phases. Rebuild for a different drawing,
    discretization, support or preload.
    """

    def __init__(
        self,
        section: PreparedSection,
        *,
        support: Literal["grid_lines", "free"],
        phases: ArrayLike | None,
        preload: SectionState | None,
        cache_phases: int,
    ):
        if section._periodic is None:
            raise ValueError("Local stability requires a periodic section.")
        if support not in ("grid_lines", "free"):
            raise ValueError("Select support='grid_lines' or support='free'.")
        if type(cache_phases) is not int or cache_phases < 0:
            raise ValueError("cache_phases must be a nonnegative integer.")
        samples = phase_grid() if phases is None else np.atleast_2d(_real(phases, "phases"))
        if (
            samples.ndim != 2
            or samples.shape[1] != 2
            or not len(samples)
            or np.any(abs(samples) > np.pi)
        ):
            raise ValueError("Use phase pairs in radians in [-pi, pi] with shape (count,2).")
        self._section = section
        self._cell = section._periodic
        self._support = support
        self._preload = preload
        self._phases = _readonly(samples.copy())
        self._cache_phases = cache_phases
        self._cache: OrderedDict[tuple[float, float], _Phase] = OrderedDict()
        self._G0 = None if preload is None else geometric(self._cell, self._state(preload))

    @property
    def section(self) -> PreparedSection:
        return self._section

    @property
    def support(self) -> str:
        return self._support

    @property
    def preload(self) -> SectionState | None:
        return self._preload

    @property
    def phases(self):
        return self._phases

    @property
    def cache_phases(self) -> int:
        return self._cache_phases

    def _state(self, state: SectionState):
        if not isinstance(state, SectionState) or state.section is not self.section:
            raise ValueError("Use a state from this exact prepared section.")
        if state.strain.ndim != 1:
            raise ValueError("Supply a single section state for a direct local search.")
        return state._mechanical()

    def _phase(self, phase):
        if phase in self._cache:
            self._cache.move_to_end(phase)
            return self._cache[phase]
        result = _Phase(self._cell, phase, self.support == "grid_lines", self._G0)
        if self.cache_phases:
            self._cache[phase] = result
            if len(self._cache) > self.cache_phases:
                self._cache.popitem(last=False)
        return result

    def reduce(self, training: SectionState | None = None, *, modes: int = 5) -> RitzSearch:
        """Build a reusable Ritz basis for many states on this same drawing.

        Default training directions are axial, hoop and equibiaxial
        compression and both signs of shear, all at fixed curvature.
        Rerun governing rows with the direct solver before accepting them.
        """
        from tensyl.periodic.reduced import build

        return build(self, training, modes)

    def solve(self, increment: SectionState) -> LocalBuckling:
        """Check preload + factor * increment at the specified phase samples."""
        eta = self._state(increment)
        if not np.any(eta):
            raise ValueError("The local increment needs nonzero membrane prestress.")
        G = geometric(self._cell, eta)
        if not np.any(G.data):
            raise ValueError("The increment has no membrane prestress.")
        best = np.inf
        mode = None
        factors = np.empty(len(self.phases))
        for i, (x, y) in enumerate(self.phases):
            phase = (float(x), float(y))
            factor, v, residual = self._phase(phase).lowest(G)
            factors[i] = factor
            if factor < best:
                mode = _mode(self._cell, phase, v, residual)
                best = factor
        factors.setflags(write=False)
        return LocalBuckling(self.support, self.phases, factors, mode, increment, self.preload)
