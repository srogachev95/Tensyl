"""Integrate the change of section over the physical angular boundaries."""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, gcd

import numpy as np
from scipy.special import roots_legendre

from tensyl.shells import _harmonics


@dataclass(slots=True)
class _Strip:
    name: str
    indices: slice
    shape: np.ndarray
    reference: np.ndarray
    weights: np.ndarray
    abd: np.ndarray
    thermal: np.ndarray
    phi: np.ndarray
    theta: np.ndarray

    def boundary(self, model, name, dt):
        """Leibniz rule on each physical interval at fixed reference radius.

        The right and left endpoints of the angular integral have opposite
        signs. Under change of aperture they move in opposite directions.
        A positive center rotation translates both by the same angle.
        """
        land = model.lands[self.name]
        repeat = model.repeats
        radius = self.reference[..., 0]
        r = radius[0, 0] if land.span is not None or np.ptp(radius) == 0 else radius
        angles = land._points(r, repeat, "land", np.array([-1.0, 1.0]))
        phi = _harmonics.basis(model.orders, angles)
        weights = model.base._mesh.weights[self.indices] * (repeat / (2 * np.pi))
        if name == "width":
            weights = weights / radius
        pair = (-1.0, 1.0) if name == "angle" else (0.5, 0.5)
        edges = weights[..., None] * np.tile(pair, land.count // repeat)
        return (
            self.shape,
            self.reference,
            edges,
            self.abd,
            self.thermal * dt,
            np.zeros(len(edges)),
            phi,
        )

    def args(self, dt):
        # Integrate the constitutive difference only. All pressure work
        # already belongs to the uniform reference surface.
        return (
            self.shape,
            self.reference,
            self.weights,
            self.abd,
            self.thermal * dt,
            np.zeros(len(self.shape)),
            self.phi,
        )


def _strip(mesh, name, land, orders, cutoff):
    span = mesh.spans[name]
    radius = mesh.reference[span, :, 0]
    repeat = gcd(*orders)
    aperture = land.aperture(radius)
    # The largest phase in a quartic membrane product over [-1,1] is
    # 4*n_max*aperture/2. A conservative starting rule for the Fourier
    # moments. Increase the minimum order to test nonlinear bending.
    degree = max(land.quadrature, 8 + ceil(2 * cutoff * float(np.max(aperture))))
    t, w = roots_legendre(degree)
    copies = land.count // repeat
    r = radius[0, 0] if np.ptp(aperture) == 0 else radius
    theta = land._points(r, repeat, "land", t)
    phi = _harmonics.basis(orders, theta)
    # Work per radian on a sector of angular extent 2*pi/repeat.
    weights = (mesh.weights[span] * aperture * repeat / (4 * np.pi))[..., None] * np.tile(w, copies)
    layer = land.section.thermal
    thermal = np.zeros(6) if layer is None else layer.equivalent_load(1.0)[:6]
    return _Strip(
        name,
        span,
        mesh.shape[span],
        mesh.reference[span],
        weights,
        land.section.abd - mesh.abd[span],
        thermal - mesh.thermal[span],
        phi,
        theta,
    )


class Projection:
    """One set of angular test and trial functions at fixed geometry and order.

    Use the same uniform quadrature for the background and joint compatibility
    as in a homogeneous shell. Corrections need evaluations only on the named
    parts. The discrete grid inside each smeared section never appears here.
    """

    def __init__(self, mesh, orders, phi, lands, *, cutoff=None):
        self.phi = phi
        self.strips = tuple(
            _strip(mesh, name, land, orders, orders[-1] if cutoff is None else cutoff)
            for name, land in lands.items()
        )

    def residual(self, local, args, dt, *, loads_only=False):
        force = _harmonics.residual(local, *args, phi=self.phi)
        if self.strips:
            force = force.copy()
            for p in self.strips:
                data = p.args(dt)
                if loads_only:
                    if not dt:
                        continue
                    data = (*data[:3], np.zeros_like(p.abd), *data[4:])
                force[p.indices] += _harmonics.residual(local[p.indices], *data)
        return force

    def derivatives(self, local, args, dt):
        f, k = _harmonics.derivatives(local, *args, phi=self.phi)
        if self.strips:
            f, k = f.copy(), k.copy()
            for p in self.strips:
                df, dk = _harmonics.derivatives(local[p.indices], *p.args(dt))
                f[p.indices] += df
                k[p.indices] += dk
        return f, k

    def product(self, local, direction, args, dt):
        action = _harmonics.product(local, direction, *args, phi=self.phi)
        if self.strips:
            action = action.copy()
            for p in self.strips:
                action[p.indices] += _harmonics.product(
                    local[p.indices], direction[p.indices], *p.args(dt)
                )
        return action
