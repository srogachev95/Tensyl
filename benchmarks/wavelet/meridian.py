"""Track the same real buckling group as the lengthwise mesh changes."""

import sys
from dataclasses import asdict, replace

import numpy as np
from scipy.special import roots_legendre

from tensyl.shells.analysis.cluster import first_group
from tensyl.shells.element.mesh import interpolate

from .cluster import overlap
from .groups import PAIRED
from .integration import INCREMENT, drawing
from .peer import SAMPLES, WIDE
from .peer import cases as drawings
from .review import key, rows
from .space import quadrature
from .study import Barrel, Case, emit


def phase_field(group, k, theta):
    if not k:
        return group.space.at(theta)
    jets = group.space.phases(theta, 6, k)
    if len(jets) == 1:
        return jets[0]
    if group.copies != 2:
        raise ValueError("This comparison needs both partners of the mirror pair.")
    return jets[0] - 1j * jets[1]


def field(bar, group, k, theta, weights):
    """Local nodal displacements and their angular derivatives on a common rule."""
    phi = phase_field(group, k, theta) * np.sqrt(weights[:, None, None])
    q = group.amplitudes[:-1].reshape(-1, bar.ne + 1, 6, group.space.width)
    local = np.concatenate((q[:, :-1], q[:, 1:]), axis=2)
    samples = np.einsum("meiw,tjw->mejit", local, phi, optimize=True)
    return samples.reshape(len(q), bar.ne, 36, len(theta))


def work(bar, x, theta):
    """Integrate the full ABD work before quoting the bending term on its own."""
    strip = abs(theta) < bar.edge
    full = np.zeros(x.shape[:2])
    bending = np.zeros_like(full)
    for region, mask in enumerate((~strip, strip)):
        q = x[..., mask]
        full += np.einsum("meit,ij,mejt->me", q.conj(), bar.elastic[region], q, optimize=True).real
        B = bar.B[:, 3:]
        D = bar.abd[region, 3:, 3:]
        H = np.einsum("qci,cd,qdj,q->ij", B, D, B, bar.meridian_weights, optimize=True)
        bending += np.einsum("meit,ij,mejt->me", q.conj(), H, q, optimize=True).real
    return full, bending


def motion(bar, x, stations):
    """Integrate the RMS half-wave and keep the weighted physical radial samples."""
    nodes, weights = roots_legendre(4)
    u = (np.arange(stations)[:, None] + (nodes + 1) / 2) / stations
    element = np.floor(bar.ne * u[:, 0]).astype(int)
    local = bar.ne * u - element[:, None]
    _, shape, jac = interpolate(bar.section, element, local)
    area = jac * weights * bar.ne / (2 * stations)
    shape = shape[:, :, :2] * np.sqrt(area[:, :, None, None, None])
    v = np.einsum("eqaji,meit->meqajt", shape, x[:, element, :12], optimize=True)
    power = np.sum(abs(v) ** 2, axis=(1, 2, 4, 5))
    half_wave = np.pi * np.sqrt(power[:, 0] / power[:, 1])
    return half_wave, v[:, :, :, 0, 1].reshape(len(x), -1).T


def inspect(bar, groups, theta, weights, stations):
    phases, radial = [], {}
    for k, group in groups.items():
        if not group.count:
            continue
        x = field(bar, group, k, theta, weights)
        elastic, bending = work(bar, x, theta)
        total = elastic.sum(axis=1)
        if not np.allclose(total, 1, atol=2e-6, rtol=0):
            raise ArithmeticError(f"Phase {k} failed the elastic work check at {total}.")
        half_wave, radial[k] = motion(bar, x, stations)
        phases.append(
            dict(
                phase=k,
                real=group.count,
                kip=(-1000 / group.spectrum.values).tolist(),
                half_wave_in=half_wave.tolist(),
                elastic=total.tolist(),
                bending=bending.sum(axis=1).tolist(),
                peak_element=np.argmax(bending, axis=1).tolist(),
            )
        )
    return phases, radial


def compare(case, finer, *, order=36):
    if type(order) is not int or order < 6 or order % 6:
        raise ValueError("Choose a positive multiple of six for the angular cutoff.")
    if not case.elements < finer:
        raise ValueError("Increase the number of meridian elements.")
    cases = (case, replace(case, elements=finer))
    states = [
        drawing(c)
        .fourier(range(0, order + 1, 6), enrichment=PAIRED)
        .solve(INCREMENT, geometry="linear")
        for c in cases
    ]
    cluster = first_group(*((state, range(order + 1)) for state in states))
    if cluster.counts[0] != cluster.counts[1]:
        raise ArithmeticError(f"The group changed dimension or phase at {cluster.counts}.")
    bars = list(map(Barrel, cases))
    theta, weights = quadrature(SAMPLES, bars[0].edge, extra=12)
    # Split the common rule at each element end on both meshes.
    stations = int(np.lcm(case.elements, finer))
    rows, shapes = zip(
        *(
            inspect(bar, g, theta, weights, stations)
            for bar, g in zip(bars, cluster.meshes, strict=True)
        ),
        strict=True,
    )
    if any(np.linalg.matrix_rank(v) != v.shape[1] for samples in shapes for v in samples.values()):
        raise ArithmeticError("Incomplete radial group.")
    matches = {k: overlap(a, shapes[1][k])[1] for k, a in shapes[0].items()}
    return dict(
        shifts_kip=(np.array(cluster.shifts) * 1000).tolist(),
        coarse=rows[0],
        refined=rows[1],
        min_squared_cosine=min(matches.values()),
    )


def accepted_meshes():
    """The last two lengthwise meshes, even when a lower order ran last."""
    histories = rows("mirror/length")
    expected = {key(asdict(c)) for c in drawings("holdout") + drawings("matrix")}
    if len(histories) != len(expected) or set(map(key, histories)) != expected:
        raise ValueError("Missing or duplicate development drawing.")
    for run in histories:
        mesh = max(run["history"], key=lambda r: (r["level"], r["order"]))
        if run["reason"] != "compared" or run["factor"] != mesh["factor"]:
            raise ValueError("A missing first-load comparison leaves its shape unresolved.")
        fine, order = mesh["elements"], mesh["order"]
        pair = [
            t for t in run["history"] if t["elements"] in (fine // 2, fine) and t["order"] == order
        ]
        if sorted(t["elements"] for t in pair) != [fine // 2, fine] or not all(
            t["fit"] == dict(asdict(PAIRED), details=[])
            and t["basis"]["orders"] == list(range(0, order + 1, 6))
            for t in pair
        ):
            raise ValueError("Use both accepted meridians with the recorded angular field.")
        yield Case(*key(run), elements=fine // 2), fine, order


def report(trials):
    for case, finer, order in trials:
        data = dict(**asdict(case), finer=finer, order=order)
        try:
            emit(**data, **compare(case, finer, order=order))
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            emit(**data, status="unresolved", diagnostic=str(exc))


if __name__ == "__main__":
    if sys.argv[1:] == ["automatic"]:
        report(accepted_meshes())
        sys.exit()
    if sys.argv[1:]:
        raise SystemExit("Run without arguments for the original study or use automatic.")
    examples = (
        (Case("outward", 2), 48),
        (Case(), 48),
        (WIDE, 48),
        (replace(WIDE, elements=48), 96),
        (replace(WIDE, elements=96), 192),
        (replace(WIDE, elements=192), 256),
        (replace(WIDE, elements=192), 384),
    )
    report((case, finer, 36) for case, finer in examples)
