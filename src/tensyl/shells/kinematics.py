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
    plane tangent components and signed meridional curvature.

    Use the same operations with NumPy for field queries and JAX for the
    derivatives of virtual work. Quadrature points must lie off the axis.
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
    return strain, dv
