"""Uniform pressure, then additional axial compression on a smeared orthogrid.

AIAA 2018-1697 section V and Table 4 supply the inward drawing.
Pressures, ideal end supports and the reflected wall are comparison choices.
Use inches, lbf, psi and compression magnitudes per undeformed circumference.
Run --refine to repeat on twice the mesh and twice the order cutoff.
"""

import argparse

import numpy as np

import tensyl as ts

radius = 165.0
length = 330.0
metal = ts.IsotropicMaterial(E=10.6e6, nu=0.33, density=0.101)


def model(*, side="inward", elements=100, rotation=False, total_height=2.803):
    """Use the skin midplane as the radius datum. Overall height includes skin."""
    drawing = ts.Orthogrid(
        skin_thickness=0.197,
        total_height=total_height,
        stringers=ts.Ribs(pitch=8.7, width=0.350),
        rings=ts.Ribs(pitch=18, width=0.350),
        material=metal,
        side=side,
    )
    part = ts.Shell(
        surface=ts.Cylinder(radius, length), section=ts.prepare(drawing), elements=elements
    )
    return ts.Assembly({"barrel": part}).prepare(
        start=ts.Edge(axial=True, radial=True, circumferential=True, rotation=rotation),
        end=ts.Edge(radial=True, circumferential=True, rotation=rotation),
    )


unit = 20000.0
compression = ts.Case(name="compression", axial_force=-unit * 2 * np.pi * radius, caps=True)


ORDERS = range(81)


def limit(tube, p, orders=ORDERS):
    """Cap thrust is present in the pressure work. Add only the applied compression."""
    preload = ts.Case(name="internal", pressure=p, caps=True)
    return tube.buckling(
        compression,
        preload=preload,
        orders=orders,
        max_factor=2.0,
        intervals=12,
        rtol=1.0e-5,
        tolerance=1.0e-8,
    )


def graham(section, p):
    """Uniform-wave comparator, NASA TM-108399 (1993), II.A.1, aligned grid.

    Return axial half waves, circumferential waves and externally applied
    compressive force per unit circumference. No knockdown. Positive p
    in psi is internal. Eliminate both tangential amplitudes by minimizing
    energy at unit transverse amplitude.
    """
    m, n = np.meshgrid(np.arange(1, 81), np.arange(4, 81), indexing="ij")
    a, b = m * np.pi / length, n / radius
    strain = np.zeros(m.shape + (6, 3))
    strain[..., 0, 0] = a
    strain[..., 1, 1] = b
    strain[..., 2, 0] = b
    strain[..., 2, 1] = a
    strain[..., 1, 2] = 1 / radius
    strain[..., 3, 2] = a * a
    strain[..., 4, 2] = b * b
    strain[..., 5, 2] = 2 * a * b
    k = strain.swapaxes(-2, -1) @ section.abd @ strain
    inplane = np.linalg.solve(k[..., :2, :2], -k[..., :2, 2:])
    effort = k[..., 2, 2] + (k[..., 2:, :2] @ inplane)[..., 0, 0]
    net = (effort + p * radius * b**2) / a**2
    i = np.unravel_index(np.argmin(net), net.shape)
    return int(m[i]), int(n[i]), float(net[i] + p * radius / 2)


def end_fraction(result):
    """Share of the nodal radial mode norm in the two end fifths, uniform mesh."""
    shape = abs(result.modes[0].shape[:, 1]) ** 2
    k = (len(shape) - 1) // 5
    return float((shape[: k + 1].sum() + shape[-k - 1 :].sum()) / shape.sum())


def run(elements, orders):
    for side in ("inward", "outward"):
        free = model(elements=elements, side=side)
        built = model(elements=elements, side=side, rotation=True)
        for p in (0.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0):
            m, n, target = graham(free.assembly.parts["barrel"].section, p)
            a = limit(free, p, orders)
            b = limit(built, p, orders)
            print(
                side,
                elements,
                p,
                m,
                n,
                round(target, 2),
                a.order,
                round(a.factor * unit, 2),
                b.order,
                round(b.factor * unit, 2),
                round(end_fraction(a), 4),
                round(end_fraction(b), 4),
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    print("side elements psi m n wave free_n free_load clamped_n clamped_load free_end clamped_end")
    run(100, range(81))
    if args.refine:
        run(200, range(161))
