"""A dead axial line traction on the first edge of every strip in the sector."""

import numpy as np

import tensyl as ts

from .finite import Cylinder
from .finite_check import specimen
from .seam import compare
from .study import emit


def apply(system, traction):
    """Apply a prescribed force per undeformed length at the common displacement."""
    space = system.model.space
    mesh = system.mesh
    strip = next(i for i in space.intervals if i.owner.endswith(":stock"))
    common = space.at(strip.start)[0]
    shape = np.einsum("eqi,eq->ei", mesh.shape[:, :, 0, 0], mesh.weights / mesh.reference[..., 0])
    load = (traction / space.period) * shape[:, :, None] * common
    system.load += system.layout.band.scatter(load.reshape(len(shape), -1))


def run(elements, cutoff, degree, traction=5000.0):
    model = specimen("line", elements, cutoff, 6, degree)
    case = ts.Case(name="axial line")
    system = Cylinder(model, case, order=8)
    apply(system, traction)
    solution = system.solve(tolerance=1e-9)
    support = 2 * np.pi * solution.constrained[0]
    length = system.mesh.nodes[-1, 0] - system.mesh.nodes[0, 0]
    applied = traction * length * model.repeats
    centers = np.linspace(0.213, 1.787, 9)
    edges = compare(system, solution.q, centers, points=12, h=0.00005)
    for i, edge in enumerate(edges):
        delta = (1 - 2 * i) * (np.array(edge["panel"]) - np.array(edge["stock"]))
        edge["applied"] = traction if i == 0 else 0.0
        delta[:, 0] -= edge["applied"]
        diff = np.linalg.norm(delta[:, :3], axis=1)
        edge.update(
            station=centers[np.argmax(diff)],
            imbalance=max(diff),
            couple=max(abs(delta[:, 3])),
            moment_station=centers[np.argmax(abs(delta[:, 3]))],
        )
    return dict(
        elements=elements,
        cutoff=cutoff,
        degree=degree,
        pressure=case.pressure,
        applied=applied,
        support=support,
        residual=solution.residual,
        width=0.2,
        centers=centers.tolist(),
        readings=edges,
    )


if __name__ == "__main__":
    for n, f, p in (
        (4, 6, 4),
        (8, 12, 6),
        (16, 24, 8),
        (32, 24, 8),
        (32, 36, 10),
        (64, 36, 10),
        (64, 48, 10),
    ):
        emit(**run(n, f, p))
