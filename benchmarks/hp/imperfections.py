"""Fit registered, signed normal offsets on complete scan rings in metres."""

import json
from dataclasses import dataclass
from pathlib import Path
from sys import argv

import numpy as np
from scipy.interpolate import CubicSpline

from . import cases, field


@dataclass(frozen=True)
class Map:
    """One angular field for each meridional station, with a cubic interpolant in u."""

    space: field.Polynomial
    coefficients: CubicSpline

    def at(self, u, theta, *, du=0, dtheta=0):
        """Return a rectangular grid. Derivatives are in part fraction and radians."""
        stations = np.atleast_1d(np.asarray(u, float))
        angles = np.atleast_1d(np.asarray(theta, float))
        if (
            stations.ndim != 1
            or angles.ndim != 1
            or du not in (0, 1, 2)
            or dtheta not in (0, 1, 2)
            or not np.all(np.isfinite(angles))
            or not np.all((stations >= 0) & (stations <= 1))
        ):
            raise ValueError("Use station fractions in [0,1], angles in radians and orders 0 to 2.")
        return self.coefficients(stations, nu=du) @ self.space.at(angles)[:, dtheta].T


def fit(space, u, theta, offset):
    """Fit each complete ring independently. Keep the mean and every sector."""
    if not isinstance(space, field.Polynomial) or space.phase or space.released:
        raise ValueError("Map geometry on a continuous, unphased polynomial field.")
    u = np.asarray(u, float)
    x = np.asarray(theta, float) % (2 * np.pi)
    y = np.asarray(offset, float)
    if (
        u.ndim != 1
        or len(u) < 4
        or u[0] != 0
        or u[-1] != 1
        or not np.all(np.diff(u) > 0)
        or x.ndim != 1
        or len(x) < 4
        or y.shape != (len(u), len(x))
        or not np.isfinite(y).all()
        or not np.isfinite(x).all()
    ):
        raise ValueError("Supply complete rings at increasing stations spanning zero to one.")
    order = np.argsort(x)
    x = x[order]
    gaps = np.diff(x, append=x[0] + 2 * np.pi)
    if min(gaps) < 1e-12 or max(gaps) > 4 * np.median(gaps):
        raise ValueError("Check for duplicate angles or a gap in the scan.")
    full = space.extend((0,), 1, 1)
    # Approximate angular L2 work on unevenly sampled rings. A repeated
    # land pattern is no reason to average the measured sectors.
    weights = np.sqrt((gaps + np.roll(gaps, 1)) / 2)
    matrix = full.at(x)[:, 0]
    q, _, rank, singular = np.linalg.lstsq(
        matrix * weights[:, None], y[:, order].T * weights[:, None], rcond=None
    )
    if rank != full.width or singular[-1] < 1e-8 * singular[0]:
        raise ValueError("Increase scan density or reduce polynomial degree.")
    return Map(full, CubicSpline(u, q.T, extrapolate=False))


def example():
    """Evaluate ovality and a single weld depression on unseen stations and angles."""
    base, _ = cases.barrel(8)
    (land,) = base.assembly.region_map.values()
    sigma = 0.022

    def signal(u, theta):
        envelope = np.exp(-0.5 * ((u[:, None] - 0.55) / 0.11) ** 2)
        dent = np.exp((np.cos(theta - land.angle) - 1) / sigma**2)
        return 0.0004 * np.cos(2 * theta) - 0.0012 * envelope * dent

    u = np.linspace(0, 1, 41)
    theta = np.arange(1440) * np.pi / 720
    samples = signal(u, theta)
    test = (u[1:] + u[:-1]) / 2
    angles = theta + np.pi / 1440
    target = signal(test, angles)
    rows = []
    for stock, panel, cuts in ((4, (6,), ()), (8, (14,), ()), (10, (7, 10, 7), (0.075, 0.925))):
        partition = field.prepare(base, panel, cuts=cuts, stock=stock).space
        scan = fit(partition, u, theta, samples)
        error = scan.at(test, angles) - target
        centers = land.angle + np.arange(land.count) * land.period
        depth = 0.0004 * np.cos(2 * centers) - scan.at(0.55, centers)[0]
        rows.append(
            dict(
                stock=stock,
                panel=panel,
                cuts=cuts,
                columns=scan.space.width,
                rms_m=float(np.sqrt(np.mean(error**2))),
                maximum_m=float(np.max(abs(error))),
                depth_m=depth.tolist(),
            )
        )
    return rows


if __name__ == "__main__":
    root = Path(argv[1])
    root.mkdir(exist_ok=True, parents=True)
    data = json.dumps(example(), indent=2, allow_nan=False)
    (root / "scan.json").write_text(data + "\n")
    print(data)
