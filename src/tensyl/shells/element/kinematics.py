"""Reference-metric thin-shell kinematics and pressure work.

Ciarlet and Mardare, An Introduction to Shell Theory, pp. 44–46.
The engineering twist is twice the change in mixed curvature, with
the sign chosen so positive curvature extends the outward fiber.
"""

from __future__ import annotations

import numpy as np


def measures(field, reference, *, xp=np):
    """Return six generalized strains and the change of volume per reference area.

    The last two axes of field contain (value, s, ss, theta, s-theta,
    theta-theta) derivatives of (axial, radial, positive azimuthal)
    displacement components. s is reference arc length. Local direction 2
    runs against positive theta. Reference stores radius, the two axial
    plane tangent components and signed meridional curvature. With an
    optional fifth component z, integrate the pressure volume at distance
    z along the current normal. Use a regular parallel surface throughout.

    Field queries use NumPy. The compiled force and stiffness in energy.py
    differentiate the same measures. Quadrature points must lie off the axis.
    """
    strain, dv, _ = volume_moments(field, reference, xp=xp)
    return strain, dv


def volume_moments(field, reference, *, x=None, xp=np):
    """Generalized strains and changes of volume and its axial first moment.

    x is the reference axial station on the datum, in assembly coordinates.
    Omit it to skip the first moment. See the shell energy derivation for
    the divergence theorem and the parallel surface normal integral.
    """
    u, us, uss, ut, ust, utt = (field[..., i, :] for i in range(6))
    r, tx, tr, k = (reference[..., i] for i in range(4))
    zero = xp.zeros_like(r)

    def vec(x, y, z):
        return xp.stack((x, y, z), axis=-1)

    def spin(v):
        # Differentiating the rotating cylindrical basis adds this term.
        return vec(0.0 * v[..., 0], -v[..., 2], v[..., 1])

    def dot(a, b):
        return xp.sum(a * b, axis=-1)

    R = r[..., None]
    tangent = vec(tx, tr, zero)
    normal = vec(-tr, tx, zero)
    hoop = vec(zero, zero, -xp.ones_like(r))
    ds = us
    dh = -(ut + spin(u)) / R
    first = tangent + ds
    second = hoop + dh
    # Use differences directly to keep very small displacements accurate.
    delta_area = xp.cross(ds, hoop) + xp.cross(first, dh)
    area = normal + delta_area
    # Rationalize 1 - |area|. Subtracting two rounded unit normals
    # directly can produce a fictitious moment on an unloaded sphere.
    change = 2 * dot(normal, delta_area) + dot(delta_area, delta_area)
    norm = xp.sqrt(1.0 + change)
    dn = (delta_area - normal * (change / (1.0 + norm))[..., None]) / norm[..., None]
    current = normal + dn
    normal_loss = 0.5 * dot(dn, dn)
    dss = uss
    dhh = (utt + 2 * spin(ut) + spin(spin(u))) / (R * R)
    dsh = -(ust + spin(us)) / R
    strain = xp.stack(
        (
            dot(tangent + 0.5 * ds, ds),
            dot(hoop + 0.5 * dh, dh),
            dot(tangent, dh) + dot(ds, second),
            k * normal_loss - dot(current, dss),
            dn[..., 1] / r - dot(current, dhh),
            2 * (tr * dn[..., 2] / r - dot(current, dsh)),
        ),
        axis=-1,
    )
    # div(0, y/2, z/2)=1 in Cartesian axes. Flat closure disks have
    # zero flux. Subtract the initial volume before integrating.
    dv = 0.5 * (r * delta_area[..., 1] + u[..., 1] * area[..., 1] + u[..., 2] * area[..., 2])
    # Divergence of x(0,y/2,z/2) is x. Use the current x when computing
    # flux. A rigid axial move adds displacement times enclosed volume.
    dm = 0.0 * dv if x is None else (x + u[..., 0]) * dv + 0.5 * u[..., 0] * r * tx
    if reference.shape[-1] == 5:
        # Integrate det(I - h S) from h=0 to z along the moving
        # normal. See Dumas, Math 442 (2009), parallel surfaces,
        # Theorem 1. k and -tx/r are negative on a convex sphere.
        # Express both curvature densities as changes to avoid
        # subtracting nearly equal reference and current curvatures.
        z = reference[..., 4]
        a, b, c, d, e, f = (strain[..., i] for i in range(6))
        j = change / (1.0 + norm)  # current area ratio minus one
        h1, h2 = -k, tx / r
        mean = ((2 * b - j) * h1 + (2 * a - j) * h2 + (1 + 2 * b) * d + (1 + 2 * a) * e - c * f) / (
            2 * norm
        )
        gaussian = (h1 * e + h2 * d + d * e - 0.25 * f * f - j * h1 * h2) / norm
        shell = z * (j + z * (mean + (z / 3.0) * gaussian))
        dv = dv + shell
        if x is not None:
            # At normal distance h the axial station is x+u_x+h*n_x.
            # Integrate once with unit weight and once weighted by h.
            v0 = z * (1 + z * (0.5 * (h1 + h2) + z * h1 * h2 / 3))
            m0 = z * z * (0.5 + z * ((h1 + h2) / 3 + z * h1 * h2 / 4))
            layer = z * z * (0.5 * j + z * (2 * mean / 3 + z * gaussian / 4))
            dm = (
                dm
                + (x + u[..., 0]) * shell
                + u[..., 0] * v0
                + current[..., 0] * layer
                + dn[..., 0] * m0
            )
    return strain, dv, dm
