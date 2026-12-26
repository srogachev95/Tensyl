"""A cylinder-only derivation of the six linear strains and their second variations.

Use cubic axial interpolation in physical inches and the skin middle
surface. No calls to Tensyl's meridian interpolation, strain or energy
routines enter the matrices here. Use the benchmark's split polynomials,
section matrices, band scatter and eigensolver for the comparison.
"""

import numpy as np

from .integration import WIDE, Case, drawing, emit, run
from .pencil import Barrel
from .study import CHECK, solve


def mechanics(radius, length, t):
    """Map the value and two angular derivatives of the 12 end coordinates."""
    x = np.polynomial.Polynomial([0, 1])
    cubics = [
        1 - 3 * x**2 + 2 * x**3,
        length * x * (1 - x) ** 2,
        3 * x**2 - 2 * x**3,
        length * x * x * (x - 1),
    ]
    basis = np.eye(36).reshape(3, 2, 3, 2, 36).transpose(0, 2, 1, 3, 4).reshape(3, 3, 4, 36)

    def at(order):
        shape = np.array([h.deriv(order)(t) for h in cubics]) / length**order
        return np.einsum("ijkl,k->ijl", basis, shape)

    u, ut, utt = at(0)
    a, ast, _ = at(1)
    c = at(2)[0]
    # Derivatives along the second material axis run against azimuth.
    rotation = np.array([[0, 0, 0], [0, 0, -1], [0, 1, 0]])
    b = -(ut + rotation @ u) / radius
    d = (utt + rotation @ (2 * ut + rotation @ u)) / radius**2
    e = -(ast + rotation @ a) / radius
    B = np.array([a[0], -b[2], b[0] - a[2], -c[1], -d[1], -2 * e[1]])
    # Differentiate n.a = n.b = 0, then n.n = 1 for the normal loss.
    normal = np.array([-a[1], np.zeros(36), b[1]])

    def pair(v, w):
        return v.T @ w + w.T @ v

    H = np.stack(
        [
            a.T @ a,
            b.T @ b,
            pair(a, b),
            -pair(normal, c),
            -pair(normal, d) - normal.T @ normal / radius,
            -2 * pair(normal, e),
        ]
    )
    return B, H


class Cylinder:
    stress = Barrel.stress

    def __init__(self, case):
        self.case, self.ne = case, case.elements
        part = drawing(case).assembly.parts["wall"]
        radius = part.surface.radius
        length = part.surface.length / self.ne
        self.edge = case.width / (2 * radius)
        self.abd = np.stack([part.wall.abd, part.regions[0].wall.abd])
        x, weights = np.polynomial.legendre.leggauss(7)
        weights *= radius * length / 2
        samples = [mechanics(radius, length, (z + 1) / 2) for z in x]
        self.B = np.stack([s[0] for s in samples])
        self.Bmid = mechanics(radius, length, 0)[0]
        self.initial = np.vstack([w * h for w, (_, h) in zip(weights, samples, strict=True)])
        self.elastic = np.stack(
            [
                sum(w * b.T @ abd @ b for w, b in zip(weights, self.B, strict=True))
                for abd in self.abd
            ]
        )


def compare(case):
    cylinder = Cylinder(case)
    ref = solve(cylinder, CHECK)
    state, _, row = run(case)
    f = ref.families[0]
    # Sample all six resultants on both sides of both edges before
    # comparing eigenvalues. Both calculations use inches and lbf.
    t = f.theta
    target = cylinder.stress(ref.q, f.phi, t, True)[0, 0]
    actual = np.empty_like(target)
    for name, mask in [("land", abs(t) < cylinder.edge), ("acreage", abs(t) > cylinder.edge)]:
        reading = state.at("wall", u=0.5, theta=t[mask], region=name)
        actual[:, mask] = np.column_stack((reading.membrane_force, reading.moment)).T
    rms = np.sqrt((actual - target) ** 2 @ f.weights)
    return dict(
        side=case.side,
        design=case.design,
        width=case.width,
        rms_resultants=rms.tolist(),
        common_kip=row["kip"],
        spatial_kip=ref.metrics["kip"],
        start_kip=ref.metrics["reaction_kip"],
        pickup=ref.metrics["pickup"],
    )


if __name__ == "__main__":
    for case in [Case(), Case("outward"), WIDE]:
        emit(**compare(case))
