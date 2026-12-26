"""Did the order-48 mode disappear, or did the two closest loads swap places?"""

import numpy as np

from .study import CHECK, EDGE, Barrel, Case, Space, emit, quadrature, solve


def pair(bar, space):
    s = solve(bar, space, count=2)
    if s.metrics["phase"] != 3:
        raise ArithmeticError("The governing family changed.")
    theta, w = quadrature(Space("fixed", 96), bar.edge, extra=12)
    a = s.vectors[3].reshape(2, bar.ne + 1, 6, -1)[:, :, 2]
    v = (a @ s.families[3].at(theta)[:, 0].T) * np.sqrt(w)
    return s.loads[3] * 1000, v.reshape(2, -1).T


def overlap(a, b):
    def unit(x):
        return x / np.linalg.norm(x, axis=0)

    def basis(x):
        return np.linalg.qr(x, mode="reduced")[0]

    mac = abs(unit(a).conj().T @ unit(b)) ** 2
    cosines = np.linalg.svd(basis(a).conj().T @ basis(b), compute_uv=False)
    return mac.tolist(), float(min(cosines) ** 2)


if __name__ == "__main__":
    bar = Barrel(Case("outward", 2))
    ref, b = pair(bar, CHECK)
    for name, space in [
        ("fixed24", Space()),
        ("fixed48", Space("fixed", 48)),
        ("edge", EDGE),
        ("fixed96", Space("fixed", 96, project=True)),
    ]:
        loads, a = pair(bar, space)
        mac, least = overlap(a, b)
        emit(name=name, reference=ref.tolist(), kip=loads.tolist(), mac=mac, min_overlap=least)
