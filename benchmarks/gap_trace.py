"""Compare local angular traces before using them in an assembled model.

The trial motion is the fourth difference of shifted periodic Bernoulli
polynomials. It is zero, including the first derivative, outside one gap.
The two approximations are sampled at points independent of their quadrature.
"""

import json
from math import pi

import numpy as np

from tensyl.shells.system._angular import Angular, jets
from tensyl.study.drawing.basis import hoop


def compare(count):
    gap = pi / 18
    knots = np.linspace(-gap / 2, gap / 2, 5)
    weights = np.array([1.0, -4.0, 6.0, -4.0, 1.0])
    space = Angular((0, 4, 8), 4, 33, knots)

    def raw(theta):
        field = jets(theta, knots, space.period)[..., 5:] @ weights
        # The fourth difference of the common quartic leaves a constant.
        # Remove it with the order-zero coordinate.
        field[..., 0] -= ((knots[1] - knots[0]) / space.period) ** 4
        return field

    center = raw(np.array([0.0]))[0, 0]
    x = np.linspace(-pi / 4, pi / 4, 1001)
    target = raw(x)[:, 0] / center
    coeff = raw(space.theta)[:, 0] @ space.project / center
    a = space.at(x)[:, 0] @ coeff
    local = np.zeros_like(x)
    edges = np.linspace(-gap / 2, gap / 2, count + 1)
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        mask = (x >= lo) & (x < hi)
        data = raw(np.array([lo, hi]))[:, :2] / center
        local[mask] = hoop(lo, hi, x[mask])[0] @ data.ravel()
    tied = abs(x) > gap / 2
    return dict(
        intervals=count,
        fourier_columns=space.width,
        fourier_max_error=float(max(abs(a - target))),
        fourier_leak=float(max(abs(a[tied]))),
        local_max_error=float(max(abs(local - target))),
        local_leak=float(max(abs(local[tied]))),
    )


if __name__ == "__main__":
    for n in (2, 4, 8, 16):
        print(json.dumps(compare(n)))
