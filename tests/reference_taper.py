"""Full-circumference check of the enriched four-element taper.

Run with uv run --extra solver --group reference python tests/reference_taper.py.

Check the first load and the reconstructed shape against the unrestricted
pencil. The mesh, wall properties and trial functions are shared with the
family calculation. Use the frozen JAX derivatives of the point energy,
separate angular quadrature, a dense preload solve and LAPACK's dense
generalized eigensolver. See docs/theory/shell-energy.md for the strain
convention and docs/user-guide/stability.md for frozen-stress work.
"""

from dataclasses import replace
from typing import TYPE_CHECKING

import numpy as np
from numpy.linalg import norm
from scipy.linalg import cho_solve, cholesky, eigh, solve_triangular
from scipy.special import roots_legendre

import tensyl as ts
from tensyl.shells.system.compact import Fit

if TYPE_CHECKING or __package__:
    from . import jax_reference as ref
else:
    import jax_reference as ref


def drawing(surface=None):
    metal = ts.IsotropicMaterial(70e9, 0.0, alpha=23e-6)
    sheet = ts.Wall(ts.Sheet(0.01, metal))
    seam = ts.Wall(ts.Sheet(0.014, replace(metal, nu=0.27)), offset=-0.002)
    land = ts.Land(wall=seam, count=6, width=0.2, angle=0.13)
    cone = ts.Shell(surface=surface or ts.ConicalFrustum(1.0, 2.0, 3.0), wall=sheet, elements=4)
    base = ts.Assembly({"wall": cone}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge(radial=True, circumferential=True, rotation=True)
    )
    return base.with_regions({"wall": (land,)}).fourier(orders=(0, 6), enrichment="fixed"), land


def rule(space, land, radius):
    # Integrate the actual wall directly. No angular copies or padding.
    period = 2 * np.pi / land.count
    half = land.width / (2 * radius)
    centers = land.angle + period * np.arange(land.count)
    # A fixed-width strip can cross zero as the head radius decreases.
    edges = np.r_[centers - half, centers + half] % (2 * np.pi)
    cuts = np.unique(np.r_[0.0, space.breaks, edges, 2 * np.pi])
    a, b = cuts[:-1], cuts[1:]
    x, w = roots_legendre(18)
    theta = ((a + b)[:, None] / 2 + (b - a)[:, None] / 2 * x).ravel()
    weights = ((b - a)[:, None] * w / (4 * np.pi)).ravel()
    inside = abs((theta - land.angle + period / 2) % period - period / 2) < half
    assert abs(weights.sum() - 1.0) < 1e-13
    assert abs(weights[inside].sum() - land.count * half / np.pi) < 1e-13
    return space.at(theta).reshape(len(theta), -1), weights, inside


def point(shape, reference):
    # At zero, differentiate each strain separately. A negative unit
    # thermal offset selects the corresponding positive strain term.
    zero = np.zeros(18)
    C = np.zeros((6, 6))
    F = shape.reshape(9, 12)
    T = np.zeros((18, 36))
    T[:9, :12], T[9:15, 12:24], T[15:, 24:] = F, F[:6], F[:3]
    J = np.array([ref.energy_gradient(zero, reference, C, -u, 0.0) for u in np.eye(6)])
    H = np.array([ref.energy_hessian(zero, reference, C, -u, 0.0) for u in np.eye(6)])
    return J @ T, T.T @ H @ T


def contribute(out, meridian, angular):
    # Each angular Gram matrix multiplies a different 36-by-36 Hessian.
    # Flatten the three derivative indices separately from the twelve
    # meridian coordinates. There is no coupled 1452-by-1452 point matrix.
    count = len(meridian)
    w = angular.shape[-1] // 3
    left = meridian.reshape(count, 3, 12, 3, 12).transpose(2, 4, 0, 1, 3)
    right = angular.reshape(count, 3, w, 3, w).transpose(0, 1, 3, 2, 4)
    local = left.reshape(144, -1) @ right.reshape(-1, w * w)
    out += local.reshape(12, 12, w, w).transpose(0, 2, 1, 3)


def assemble(model, land, space, free, q=None):
    """Accumulate elastic stiffness or geometric work at the supplied preload."""
    mesh, w = model.base._mesh, space.width
    ids = np.full(free.shape, -1, int)
    ids[free] = np.arange(free.sum())
    result = np.zeros((free.sum(), free.sum()), order="F")
    for e, nodes in enumerate(mesh.indices):
        local = np.zeros((12, w, 12, w))
        for s, weight in enumerate(mesh.weights[e]):
            reference = mesh.reference[e, s]
            phi, weights, seam = rule(space, land, reference[0])
            weights *= weight
            J, H = point(mesh.shape[e, s], reference)
            if q is None:
                meridian = np.stack([J.T @ C @ J for C in (mesh.abd[e], land.wall.abd)])
                coefficients = np.column_stack((~seam, seam))
            else:
                meridian = H
                values = (phi.reshape(-1, w) @ q[nodes].T).reshape(len(phi), 36)
                strain = values @ J.T
                coefficients = strain @ mesh.abd[e].T
                coefficients[seam] = strain[seam] @ land.wall.abd.T
            grams = np.stack([phi.T @ ((weights * col)[:, None] * phi) for col in coefficients.T])
            contribute(local, meridian, grams)
        slots = ids[nodes].ravel()
        keep = slots >= 0
        result[np.ix_(slots[keep], slots[keep])] += local.reshape(12 * w, -1)[np.ix_(keep, keep)]
    return result


def check(*, details=False, surface=None):
    model, land = drawing(surface)
    print(model.base.assembly.parts["wall"].surface, "detail", details)
    if details:
        fit = Fit(stock=3, reach=0, sharp=False, details=(("wall/land:0:stock", 0, 0),))
        model = model.base.fourier(orders=model.orders, enrichment=fit)
    space = model.space.extend(tuple(range(7)), model.angles * model.repeats, 1)
    # Both cuts restrain radial and hoop translation and the normal
    # slope. Axial translation is free only for uniform end shortening.
    free = np.ones((model.base._mesh.size, space.width), bool)
    free[[0, 2, 3, 4, -4, -3, -2]] = False
    free[-6, 1:] = False
    case = ts.Case(name="compression", axial_force=-1e6, caps=True)
    f = np.zeros(free.shape)
    f[-6, 0] = case.axial_force / (2 * np.pi)
    K = assemble(model, land, space, free)
    # Diagonal scaling limits the spread between smooth and edge modes.
    D = np.diag(K) ** -0.5
    K *= D[:, None]
    K *= D
    L = cholesky(K, lower=True)
    q = np.zeros(free.shape)
    q[free] = D * cho_solve((L, True), D * f[free])
    balance = norm(K @ (q[free] / D) - D * f[free]) / norm(D * f[free])
    print(len(D), "free coordinates, relative equilibrium residual", balance)
    assert balance < 1e-10
    G = assemble(model, land, space, free, q)
    G *= D[:, None]
    G *= D
    eigen, vectors = eigh(G, K, subset_by_index=(0, 2))
    print("first three reciprocal loads", *(-eigen))

    def residual(v, mu):
        a = G @ v

        def metric(x):
            return norm(solve_triangular(L, x, lower=True))

        return metric(a + mu * (K @ v)) / metric(a)

    dense_error = residual(vectors[:, 0], -eigen[0])
    print("dense relative eigenpair residual", dense_error)
    assert dense_error < 1e-9
    state = model.solve(case, geometry="linear")
    transferred = space.transfer(model.space, state.q.reshape(-1, model.width))
    preload = norm(L.T @ ((transferred - q)[free] / D)) / norm(L.T @ (q[free] / D))
    print("preload difference in the dense elastic metric", preload)
    assert preload < 1e-7
    mode = state.linear_buckling(orders=range(7))
    value_error = abs(mode.reciprocal / eigen[0] + 1)
    mode_error = residual(mode._amplitude[free] / D, mode.reciprocal)
    print("family reciprocal and bound", mode.reciprocal, mode.bound)
    print("family relative eigenvalue error", value_error)
    print("family relative mode residual in dense metric", mode_error)
    assert mode.status == "predicted"
    assert mode.bound is not None and mode.bound < eigen[0]
    assert value_error < 1e-7
    assert mode_error < 1e-7


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles", action="store_true")
    options = parser.parse_args()
    check()
    check(details=True)
    if options.profiles:
        for surface in (
            ts.ConicalFrustum(2.0, 1.0, 3.0),
            ts.CircularArc(radius_start=1.0, radius=2.0, angle_start=-0.4, angle_end=0.2),
            ts.EllipsoidalHead(radius=1.6, depth=2.4, end="end", cut_radius=0.5),
        ):
            check(details=True, surface=surface)
