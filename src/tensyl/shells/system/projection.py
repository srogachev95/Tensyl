"""Integrate the change of section over the physical angular boundaries."""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, gcd
from weakref import ref

import numpy as np
from scipy.special import roots_legendre

from tensyl.shells.drawing.lands import Land
from tensyl.shells.element import harmonics
from tensyl.shells.element.mesh import interpolate
from tensyl.shells.system import angular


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
    band: Land
    meridional: np.ndarray

    def boundary(self, model, name, dt):
        """Leibniz rule on each physical interval at fixed reference radius.

        The right and left endpoints of the angular integral have opposite
        signs. Under change of aperture they move in opposite directions.
        A positive center rotation translates both by the same angle.
        """
        land = self.band
        repeat = model.repeats
        radius = self.reference[..., 0]
        r = radius[0, 0] if land.span is not None or np.ptp(radius) == 0 else radius
        angles = land._points(r, repeat, "land", np.array([-1.0, 1.0]))
        phi = harmonics.basis(model.orders, angles)
        weights = self.meridional * (repeat / (2 * np.pi))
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


def _arc(space, land, radius, degree):
    """Split the physical land at the fixed knots of each meridian station."""
    if np.ndim(radius) == 0:
        return space.arc(land, radius, degree)
    rules = [space.arc(land, x, degree) for x in radius.ravel()]
    n = max(len(a) for a, _ in rules)
    theta = np.zeros((len(rules), n))
    weights = np.zeros_like(theta)
    for i, (a, v) in enumerate(rules):
        theta[i, : len(a)] = a
        weights[i, : len(a)] = v
    return theta.reshape(*radius.shape, n), weights.reshape(*radius.shape, n)


def _rule(land, radius, orders, repeat, degree, space):
    """Share only the angular rule. A change in gauge still changes the section."""
    cache = angular._active.get()
    if cache is not None:
        key = (
            None if space is None else ref(space),
            tuple(orders),
            repeat,
            degree,
            land.count,
            land.angle,
            land.width,
            land.span,
            radius.shape,
            radius.tobytes(),
        )
        if (saved := cache.get(key)) is not None:
            return saved
    if space is not None and space.knots:
        theta, weights = _arc(space, land, radius, degree)
    else:
        t, w = roots_legendre(degree)
        theta = land._points(radius, repeat, "land", t)
        weights = np.tile(w, land.count // repeat)
    phi = harmonics.basis(orders, theta) if space is None else space.at(theta)
    result = theta, weights, phi
    if cache is not None:
        cache.keep(key, result, sum(a.nbytes for a in result) + radius.nbytes)
    return result


def _strip(mesh, name, land, orders, cutoff, space):
    span = mesh.spans[name]
    shape, ref, meridional = mesh.shape[span], mesh.reference[span], mesh.weights[span]
    if land.start != 0 or land.end != 1:
        # Integrate only the occupied length of cut elements. The interpolation
        # still refers to the original nodes, including any end clustering.

        shell = mesh.assembly.parts[name]
        bounds = shell.stations
        first = np.searchsorted(bounds, land.start, side="right") - 1
        last = np.searchsorted(bounds, land.end, side="left")
        span = slice(span.start + first, span.start + last)
        i = np.arange(first, last)
        a, b = bounds[i], bounds[i + 1]
        lo = (np.maximum(land.start, a) - a) / (b - a)
        hi = (np.minimum(land.end, b) - a) / (b - a)
        g, gw = roots_legendre(mesh.quadrature)
        half = (hi - lo)[:, None] / 2
        xi = lo[:, None] + half * (1 + g)
        ref, shape, jac = interpolate(shell, i, xi)
        meridional = jac * ref[..., 0] * half * gw
    radius = ref[..., 0]
    repeat = gcd(*orders, land.count)
    aperture = land.aperture(radius)
    # The largest phase in a quartic membrane product over [-1,1] is
    # 4*n_max*aperture/2. A conservative starting rule for the Fourier
    # moments. Increase the minimum order to test nonlinear bending.
    degree = max(land.quadrature, 8 + ceil(2 * cutoff * float(np.max(aperture))))
    r = radius[0, 0] if np.ptp(aperture) == 0 else radius
    theta, w, phi = _rule(land, r, orders, repeat, degree, space)
    # Work per radian on a sector of angular extent 2*pi/repeat.
    if space is not None and space.knots:
        weights = meridional[..., None] * w
    else:
        weights = (meridional * aperture * repeat / (4 * np.pi))[..., None] * w
    layer = land.wall.thermal
    thermal = np.zeros(6) if layer is None else layer
    return _Strip(
        name,
        span,
        shape,
        ref,
        weights,
        land.wall.abd - mesh.abd[span],
        thermal - mesh.thermal[span],
        phi,
        theta,
        land,
        meridional,
    )


class Projection:
    """One set of angular test and trial functions at fixed geometry and order.

    Use the same uniform quadrature for the background and joint compatibility
    as in a homogeneous shell. Corrections need evaluations only on the named
    parts. The discrete grid inside each smeared section never appears here.
    """

    @property
    def fixed_partition(self):
        """The unloaded elastic integral separates on a fixed angular partition."""
        return bool(self.space and self.space.knots and all(s.theta.ndim == 1 for s in self.strips))

    def __init__(self, mesh, orders, phi, *, cutoff=None, space=None):
        self.space = space
        self.phi = phi
        self.strips = tuple(
            _strip(mesh, name, land, orders, orders[-1] if cutoff is None else cutoff, space)
            for name, shell in mesh.assembly.parts.items()
            for land in shell.regions
        )

    def args(self, args):
        return args if self.space is None else self.space.args(args)

    def inertia(self, mesh, force, acceleration):
        """Add the mass contrast in each retained Fourier column, per radian."""
        for p in self.strips:
            panel = mesh.assembly.parts[p.name].wall
            contrast = p.band.wall.areal_mass - panel.areal_mass
            moments = np.einsum("...a,...ak->...k", p.weights, p.phi[..., 0, :])
            action = np.einsum("eqk,eqi->eik", moments, p.shape[:, :, 0, 0])
            np.add.at(force, mesh.indices[p.indices], -acceleration * contrast * action)

    def initial_force(self, args, dt, zero):
        """At the undeformed state only pressure and initial stresses do work."""
        if not dt and not np.any(args[4]) and not np.any(args[5]):
            return np.zeros_like(zero)
        return self.residual(zero, args, dt)

    def residual(self, local, args, dt, *, loads_only=False):
        force = harmonics.residual(local, *self.args(args), phi=self.phi)
        if self.strips:
            force = force.copy()
            for p in self.strips:
                data = p.args(dt)
                if loads_only:
                    if not dt:
                        continue
                    data = (*data[:3], np.zeros_like(p.abd), *data[4:])
                force[p.indices] += harmonics.residual(local[p.indices], *data)
        return force

    def derivatives(self, local, args, dt):
        f, k = harmonics.derivatives(local, *self.args(args), phi=self.phi)
        if self.strips:
            f, k = f.copy(), k.copy()
            for p in self.strips:
                df, dk = harmonics.derivatives(local[p.indices], *p.args(dt))
                f[p.indices] += df
                k[p.indices] += dk
        return f, k

    def product(self, local, direction, args, dt):
        action = harmonics.product(local, direction, *self.args(args), phi=self.phi)
        if self.strips:
            action = action.copy()
            for p in self.strips:
                action[p.indices] += harmonics.product(
                    local[p.indices], direction[p.indices], *p.args(dt)
                )
        return action
