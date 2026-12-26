"""Clamped polynomials whose physical support follows a smooth meridian.

The amplitude still belongs to the meridian element. This calculation
supplies the extra derivatives when either limit moves along that element.
All geometric triples give value and two derivatives in arc length.
"""

import numpy as np

from tensyl.shells.system.compact import parent


def arc(profile, data):
    """Convert value and two derivatives in the drawing parameter to arc length."""
    speed = profile.speed
    if not np.all(np.isfinite(speed) & (speed > 0)):
        raise ValueError("Use a regular meridian with positive speed.")
    value, first, second = data
    rate = (profile.x_u * profile.x_uu + profile.radius_u * profile.radius_uu) / speed**2
    return value, first / speed, (second - rate * first) / speed**2


def aperture(width, radius):
    """Differentiate the drawn width w = r * span twice along the shell."""
    w, ws, wss = width
    r, rs, rss = radius
    if np.any(np.real(r) <= 0) or np.any(np.real(w) <= 0):
        raise ValueError("Terminate the support before its radius or width vanishes.")
    span = w / r
    first = (ws - rs * span) / r
    return span, first, (wss - rss * span - 2 * rs * first) / r


def columns(theta, center, span, period, degree, *, interior=False):
    """Return value, s, ss, theta, s-theta and theta-theta of each column.

    Evaluate at fixed physical azimuth. A complex step on a drawing
    coordinate also accepts motion of the integration point. At a break
    choose the limit explicitly for the curvature. Neither limit defines
    a two-sided shape derivative across a moving break.
    """
    if type(degree) is not int or degree < 4 or not 0 < period <= 2 * np.pi:
        raise ValueError("Use a clamped polynomial of degree four or higher on one sector.")
    theta, c, cs, css, a, b, d = np.broadcast_arrays(theta, *center, *span)
    if not all(np.isfinite(v).all() for v in (theta, c, cs, css, a, b, d)):
        raise ValueError("Supply finite support coordinates and arc derivatives.")
    if np.any((a.real <= 0) | (a.real >= period)):
        raise ValueError("The two edges must fit within one angular period.")
    u = theta - c
    u = u - period * np.rint(u.real / period)
    edge = np.abs(abs(u.real) - 0.5 * a.real) <= 16 * np.finfo(float).eps * period
    active = np.where(edge, interior, abs(u.real) < 0.5 * a.real)
    out = np.zeros((*u.shape, 6, degree - 3), dtype=np.result_type(u, a, b, d, cs, css, float))
    if not np.any(active):
        return out
    a, b, d, cs, css = (v[active, None] for v in (a, b, d, cs, css))
    x = u[active, None] / a
    t = np.where(edge[active, None], np.where(x.real < 0, 0, 1), x + 0.5)
    f, g, h = np.moveaxis(parent(t[:, 0], degree), 1, 0)
    ds = -(cs + b * x) / a
    dss = -(css + d * x + 2 * b * ds) / a
    out[active] = np.stack(
        (f, g * ds, h * ds**2 + g * dss, g / a, h * ds / a - g * b / a**2, h / a**2),
        axis=1,
    )
    return out


def product(amplitude, functions):
    """Multiply by a meridian amplitude and its first two arc derivatives."""
    u, v, w = (np.asarray(x)[..., None] for x in amplitude)
    f, fs, fss, ft, fst, ftt = np.moveaxis(functions, -2, 0)
    return np.stack(
        (u * f, v * f + u * fs, w * f + 2 * v * fs + u * fss, u * ft, v * ft + u * fst, u * ftt),
        axis=-2,
    )
