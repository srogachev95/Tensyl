"""Hold each mode fixed while exchanging independently equilibrated stress fields."""

from dataclasses import asdict

import numpy as np
from scipy.linalg import cho_solve_banded

from .peer import WIDE, fitted
from .pencil import FORCE, Barrel, Case, Family, apply_band, band, blocks, factor, modes
from .space import quadrature
from .study import CHECK, emit


def permuted(f, stress, v):
    # Rebuild the pencil from physical fields, moving the restraint mask
    # and the applied mean with the shuffled angular functions.
    order = np.random.default_rng(324 + f.k).permutation(f.width)
    phi = f.phi[:, :, order]
    fixed = f.fixed.reshape(-1, f.width)[:, order].ravel()
    b = f.barrel
    K = band(blocks(phi, phi, b.elastic, f.regions), b.ne, fixed, True)
    coeff = stress.reshape(b.ne, -1, len(f.theta)) * f.weights
    G = band(blocks(phi, phi, b.initial, coeff), b.ne, fixed, False)

    def transfer(x):
        return x.reshape(-1, f.width)[:, order].ravel()

    x = transfer(v)
    changes = []
    for old, new in ((f.K, K), (f.geometric(stress), G)):
        expected = transfer(apply_band(old, v))
        changes.append(np.linalg.norm(apply_band(new, x) - expected) / np.linalg.norm(expected))
    if f.k == 0:
        rhs = np.zeros_like(v)
        rhs[-6 * f.width] = FORCE
        q = cho_solve_banded((factor(K), True), transfer(rhs))
        ref = transfer(f.equilibrium()[0])
        changes.append(np.linalg.norm(q - ref) / np.linalg.norm(ref))
    return max(changes)


def work(f, own, other):
    G = f.geometric(own)
    loads, modeset, residual = modes(f.K, G)
    v = modeset[0]
    work = v @ apply_band(G, v)
    changed = f.geometric(other)
    swapped = v @ apply_band(changed, v)
    alternative, _, check = modes(f.K, changed)
    return dict(
        k=f.k,
        kip=1000 * loads[0],
        own=work,
        other=swapped,
        fixed_kip=-1000 / swapped,
        exchanged_kip=1000 * alternative[0],
        residual=max(residual, check),
        permutation=permuted(f, own, v),
    )


def exchange(case, reach=0.125):
    bar = Barrel(case)
    trial = fitted(36, reach=2 * reach)[1]
    # The rule splits at the fitted panel end. Include enough points on
    # every subinterval for both sets of functions and the mixed products.
    theta, w = quadrature(trial, bar.edge, extra=44)
    fields = []
    spaces = (CHECK, trial)
    for space in spaces:
        f = Family(bar, space, 0, theta, w)
        q, _ = f.equilibrium()
        fields.append(bar.stress(q, f.phi, theta))
    result = {}
    for i, name in enumerate(("split", "fitted")):
        result[name] = [
            work(Family(bar, spaces[i], k, theta, w), fields[i], fields[1 - i]) for k in range(4)
        ]
    return result


if __name__ == "__main__":
    for case in (
        Case(),
        Case("outward"),
        WIDE,
        Case("inward", 3, 6.0, 0.325),
        Case("inward", 3, 0.75, 0.36, 0.2),
    ):
        for reach in (0.0625, 0.125, 0.25):
            try:
                emit(**asdict(case), reach=reach, **exchange(case, reach))
            except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
                emit(**asdict(case), reach=reach, status="unresolved", diagnostic=str(exc))
