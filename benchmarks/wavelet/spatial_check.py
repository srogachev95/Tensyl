"""Compare the spatial shell with complete Fourier groups on the same drawing."""

from dataclasses import asdict, replace

import numpy as np
from scipy.interpolate import CubicHermiteSpline

from tensyl.shells.analysis.cluster import first_group

from .cluster import overlap
from .datum import DIMENSIONS, offset, position
from .integration import INCREMENT, WIDE, Case, drawing, emit
from .meridian import phase_field
from .spatial import LENGTH, Patch, first, sections
from .symmetry import PAIRED


def patch(case, mesh):
    t, h, ring, stringer = DIMENSIONS[case.design - 1]
    sign = 1 if case.side == "outward" else -1
    abd = sections(t, h, ring, stringer, sign, case.thickness, offset(case))
    return Patch(108 - t / 2, case.width, abd, *mesh)


def preload(shell, state):
    part = state.model.base.assembly.parts["wall"]
    target = np.stack([part.wall.abd, part.regions[0].wall.abd])
    np.testing.assert_allclose(shell.abd, target, rtol=1e-12, atol=1e-9)
    q, report = shell.preload()
    y = shell.y.points
    theta = (shell.width / 2 - y) / shell.radius
    strip = y < shell.width
    common = np.empty((6, len(theta)))
    for name, mask in (("land", strip), ("acreage", ~strip)):
        at = state.at("wall", u=0.5, theta=theta[mask], region=name)
        common[:, mask] = np.column_stack((at.membrane_force, at.moment)).T
    independent = shell.stress(q, np.array([LENGTH / 2]), y)[:, 0]
    w = shell.y.weights / shell.period
    rms = np.sqrt((independent - common) ** 2 @ w)
    section = state.pickup("wall", u=0.5).row(0, named=True)
    report.update(
        common_pickup=section["pickup"],
        common_section_kip=(section["land_force"] + section["acreage_force"]) / 1000,
        common_start_kip=(state.reactions[0, 0, 0] - INCREMENT.axial_force) / 1000,
        common_shortening=-state.displacements[-1, 0],
        rms_resultants=rms.tolist(),
        rms_N11_ratio=rms[0] / np.sqrt(common[0] ** 2 @ w),
    )
    return q, report


def radial(shell, group, phase, vectors):
    """Compare the actual clockwise phase fields at identical physical points."""
    x, y = shell.x, shell.y
    theta = (shell.width / 2 - y.points) / shell.radius
    angular = phase_field(group, phase, theta)[:, 0].conj()
    q = group.amplitudes[:-1].reshape(len(group.amplitudes) - 1, -1, 6, group.space.width)
    shape = CubicHermiteSpline(np.linspace(0, LENGTH, q.shape[1]), q[:, :, 2], q[:, :, 3], axis=1)
    a = shape(x.points) @ angular.T
    radial = vectors.T.reshape(len(q), x.size, y.size, 3)[:, :, :, 2]
    b = x.values[0] @ radial @ y.values[0].T
    weights = np.sqrt(x.weights[:, None] * y.weights)
    A, B = [(f * weights).reshape(len(q), -1).T for f in (a, b)]
    if min(np.linalg.matrix_rank(A), np.linalg.matrix_rank(B)) != len(q):
        raise ArithmeticError("Dependent radial motion.")
    return overlap(A, B)[1]


def compare(shell, full, cluster):
    G = shell.geometric(full)
    groups = cluster.meshes[0]
    last = max(-1000 / g.spectrum.values[-2] for g in groups.values() if g.count)
    next_load = min(-1000 / g.spectrum.values[-1] for g in groups.values())
    gap = (last + next_load) / 2
    if not last < gap < next_load:
        raise ArithmeticError("No common mode gap.")
    phases, matches = [], []
    for k in range(4):
        group = groups[k]
        expected = -1000 / group.spectrum.values
        retries = []
        loads, v, residual = first(shell, G, k, len(expected), gap, retries)
        n = int(np.sum(loads < gap))
        if n != len(expected) - 1:
            raise ArithmeticError(
                f"Phase {k} has {n} modes below {gap}, expected {len(expected) - 1}."
            )
        row = dict(
            phase=k,
            copies=group.copies,
            real=n * group.copies,
            common_kip=expected.tolist(),
            spatial_kip=loads.tolist(),
            residual=residual,
            real_retries=retries,
        )
        if n:
            cosine = radial(shell, group, k, v[:, :n])
            row["squared_cosine"] = cosine
            matches.append(cosine)
        phases.append(row)
    common = min(p["common_kip"][0] for p in phases)
    spatial = min(p["spatial_kip"][0] for p in phases)
    return dict(
        gap_kip=gap,
        common_kip=common,
        spatial_kip=spatial,
        difference_pct=100 * (spatial / common - 1),
        min_squared_cosine=min(matches),
        real=sum(p["real"] for p in phases),
        phases=phases,
    )


def check(case, order, meshes):
    state = (
        drawing(case)
        .fourier(range(0, order + 1, 6), enrichment=PAIRED)
        .solve(INCREMENT, geometry="linear")
    )
    cluster = None
    for mesh in meshes:
        row = dict(**asdict(case), order=order, mesh=mesh, offset_in=offset(case))
        try:
            shell = patch(case, mesh)
            full, report = preload(shell, state)
            row.update(report)
            if cluster is None:
                cluster = first_group((state, range(order + 1)))
            row.update(**compare(shell, full, cluster))
            row["status"] = "compared"
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row.update(status="unresolved", diagnostic=str(exc))
        yield row


if __name__ == "__main__":
    regular = [(36, 28, 4), (48, 28, 4), (48, 36, 6), (48, 36, 6, 2)]
    for case, order, meshes in [
        (Case(elements=96), 36, regular),
        (Case("outward", elements=96), 36, regular),
        (position("outward", 1, "middle", 96), 36, regular),
        (replace(WIDE, elements=384), 36, [(72, 22, 5), (96, 22, 5), (96, 30, 7), (96, 30, 7, 2)]),
    ]:
        for row in check(case, order, meshes):
            emit(**row)
