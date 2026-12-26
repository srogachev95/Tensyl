"""Estimate the elastic one-norm condition on the constrained cylinder bands."""

import numpy as np
from scipy.linalg import cho_solve_banded, cholesky_banded
from scipy.sparse.linalg import LinearOperator, onenormest

from tensyl.shells.system import action, families
from tensyl.shells.system.projection import Projection

from .integration import INCREMENT, Case, Fit, drawing, emit


def estimate(K):
    # Equilibrate each free coordinate to unit diagonal elastic work.
    scale = 1 / np.sqrt(K[0])
    sums = np.ones(len(scale))
    for j in range(1, min(len(K), len(scale))):
        K[j, :-j] *= scale[j:] * scale[:-j]
        sums[j:] += abs(K[j, :-j])
        sums[:-j] += abs(K[j, :-j])
    K[0] = 1
    L = cholesky_banded(K, lower=True)

    def solve(v):
        return cho_solve_banded((L, True), v, check_finite=False)

    inverse = LinearOperator((len(scale),) * 2, matvec=solve, rmatvec=solve, dtype=float)
    rng = np.random.default_rng(602)
    x = rng.normal(size=len(scale))
    # Form K x independently from its lower diagonals.
    b = x.copy()
    for j in range(1, min(len(K), len(x))):
        b[j:] += K[j, :-j] * x[:-j]
        b[:-j] += K[j, :-j] * x[j:]
    return dict(
        free=len(scale),
        condition_estimate=max(sums) * onenormest(inverse, t=1),
        solve_error=np.linalg.norm(solve(b) - x) / np.linalg.norm(x),
    )


def stiffness(base, zero, k, group):
    space = zero
    if k:
        space = zero.extend((0, *group), zero.minimum * 6, 1, cutoff=zero.cutoff, phase=k)

    def basis(theta):
        return space.phases(theta, 6, k) if k else space.at(theta)[None]

    projection = Projection(base._mesh, zero.orders, zero.phi, space=zero)
    terms = action.elastic_terms(projection, base._args(INCREMENT, 0.0), basis)
    fixed, ties = families.constraints(base, INCREMENT, space, omit_constant=bool(k))
    K = families.assemble(
        terms, base._mesh.indices, space.width, fixed, diagonal=1.0, ties=ties, compact=True
    )
    return dict(points=len(space.theta), **estimate(K))


if __name__ == "__main__":
    base = drawing(Case(elements=4))
    for n in (36, 96, 144, 192):
        for extra in (False, True):
            orders = range(0, n + 1, 6)
            trial = base.fourier(orders, enrichment=Fit(), angles=5 * n if extra else None)
            for k, group in families.split(range(n + 1), 6).items():
                row = dict(order=n, extra=extra, phase=k)
                try:
                    emit(**row, **stiffness(base, trial.space, k, group))
                except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                    emit(**row, status="unresolved", diagnostic=str(exc))
