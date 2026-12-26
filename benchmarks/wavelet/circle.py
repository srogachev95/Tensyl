"""A split polynomial reference with no imposed cyclic or mirror symmetry.

Use independent angular elements in the full cylinder. Integrate the
same axial strain variations as the sector study on each element. Only
the physical strip boundaries have two independent in-plane slopes.
"""

from dataclasses import dataclass, replace
from time import perf_counter

import numpy as np
from scipy.linalg import cho_solve_banded
from scipy.special import roots_legendre

from tensyl.shells.analysis.cluster import at_load
from tensyl.shells.element.mesh import hermite_basis
from tensyl.shells.solve.lowest import lowest
from tensyl.shells.solve.spectrum import through_gap
from tensyl.shells.system import families
from tensyl.shells.system.compact import parent

from .cluster import overlap
from .integration import COARSE, INCREMENT, drawing
from .pencil import FORCE, Barrel, Case, apply_band, factor
from .study import emit

TAU = 2 * np.pi
WIDTHS = {
    "single": (0.75,),
    "altered": (0.75, 0.75, 1.25, 0.75, 0.75, 0.75),
    "repeated": (4.0,) * 6,
}


def cylinder(case, widths, angle):
    base = drawing(case, count=1)
    land = next(iter(base.assembly.region_map.values()))
    strips = tuple(
        replace(land, angle=angle + TAU * j / len(widths), width=w, name=f"strip{j}")
        for j, w in enumerate(widths)
    )
    return base.with_regions({"wall": strips})


@dataclass(frozen=True)
class Arc:
    start: float
    length: float
    strip: int | None
    degree: int
    columns: np.ndarray

    def basis(self, x):
        h = self.length
        H = np.stack(hermite_basis(x, 0.0), axis=1) * [1, h, 1, h]
        blocks = [H, parent(x, self.degree)]
        if self.strip is not None:
            blocks.append(H[:, :, 1::2])
        return np.concatenate(blocks, axis=2) * h ** (-np.arange(3, dtype=float))[:, None]

    def rule(self, extra=0):
        u, w = roots_legendre(2 * self.degree + 2 + extra)
        return self.basis((1 + u) / 2), w * self.length / (2 * TAU)


def partition(radius, widths, angle, degrees):
    # One long clear panel needs several intervals to represent a
    # circumferential wave. Give each panel about one arc per 60 degrees.
    count = len(widths)
    if count not in (1, 6) or min(widths) <= 0 or len(degrees) != 2 or min(degrees) < 4:
        raise ValueError("Use one or six positive strip widths and two degrees of at least four.")
    half = np.array(widths) / (2 * radius)
    panels = 6 // count
    raw = []
    for i in range(count):
        c = angle + TAU * i / count
        clear = TAU / count - half[i] - half[(i + 1) % count]
        if clear <= 0:
            raise ValueError("Supply a positive panel between strips.")
        raw.append((c - half[i], 2 * half[i], i, degrees[0]))
        for j in range(panels):
            raw.append((c + half[i] + j * clear / panels, clear / panels, None, degrees[1]))
    # One Hermite value and slope at each node. The last slopes are
    # local to the stock and never enter the two normal coordinates.
    offset = 2 * len(raw)
    end = offset + sum(p - 3 for _, _, _, p in raw)
    arcs = []
    for i, (start, length, strip, p) in enumerate(raw):
        nodes = np.arange(2 * i, 2 * i + 4) % (2 * len(raw))
        cols = np.r_[nodes, np.arange(offset, offset + p - 3)]
        if strip is not None:
            cols = np.r_[cols, end + 2 * strip, end + 2 * strip + 1]
        arcs.append(Arc(start, length, strip, p, cols))
        offset += p - 3
    return arcs, end + 2 * count


def coordinates(ne, arcs, width, releases):
    fixed = np.zeros((ne + 1, 6, width), bool)
    fixed[[0, -1]] = np.array([1, 0, 1, 1, 1, 0])[:, None]
    fixed[:, 2:4, -releases:] = True
    fixed[-1, 0, 0] = False
    # Number nearby angular supports together. Fold the ring so the
    # last-to-first join has the same short reach as the other joins.
    order = sorted(range(len(arcs)), key=lambda i: min(2 * i, 2 * (len(arcs) - i) - 1))
    columns = np.concatenate([np.delete(arcs[i].columns, [2, 3]) for i in order])
    active = ~fixed.transpose(0, 2, 1)[:, columns]
    numbers = np.full(active.shape, -1, int)
    numbers[active] = np.arange(np.count_nonzero(active))
    ids = numbers[:, np.argsort(columns)].transpose(0, 2, 1)
    # One loaded translation at the end ring. A constant has value
    # one at every angular node and zero slopes and bubble coefficients.
    ids[-1, 0, : 2 * len(arcs) : 2] = ids[-1, 0, 0]
    return ids


def local(ids, arc):
    nodes = ids[:, :, arc.columns]
    return np.concatenate((nodes[:-1], nodes[1:]), axis=1).reshape(len(nodes) - 1, -1)


def stress(bar, arc, phi, q):
    C = bar.abd[int(arc.strip is not None)]
    field = np.einsum("eiw,tjw->ejit", q.reshape(bar.ne, 12, -1), phi, optimize=True)
    field = field.reshape(bar.ne, 36, -1)
    mid = C @ bar.Bmid @ field[bar.ne // 2]
    stress = np.einsum("ij,qjv,evt->eqit", C, bar.B, field, optimize=True)
    return stress.reshape(bar.ne, -1, len(phi)), mid[0]


def assemble(bar, arcs, ids, extra, q=None):
    n = int(ids.max()) + 1
    # Include the loaded translation, which appears on every arc.
    height = max(
        int(np.max(idx.max(axis=1) - np.where(idx < 0, n, idx).min(axis=1))) + 1
        for idx in (local(ids, arc) for arc in arcs)
    )
    if 3 * 8 * height * n > families.DIRECT_LIMIT:
        raise MemoryError(f"Three full-circle bands require {3 * 8 * height * n} bytes.")
    A = np.zeros((height, n), order="F")
    sections = []
    for arc in arcs:
        phi, w = arc.rule(extra)
        indices = local(ids, arc)
        if q is None:
            E = bar.elastic[int(arc.strip is not None)]
            H = np.broadcast_to(E, (bar.ne, 1, 36, 36))
        else:
            values = np.where(indices < 0, 0, q[indices])
            S, N11 = stress(bar, arc, phi, values)
            H = (S.swapaxes(1, 2) @ bar.initial.reshape(S.shape[1], -1)).reshape(bar.ne, -1, 36, 36)
            sections.append((arc.strip, float(N11 @ w)))
        terms = [(slice(None), H, (phi * np.sqrt(w[:, None, None]))[None])]
        families._accumulate(A, indices, np.ones(indices.shape), terms, len(arc.columns), {}, None)
    return A, sections


def split(case, widths, degrees, *, angle=0.0, extra=0, gap=None):
    start = perf_counter()
    bar = Barrel(case)
    radius = case.width / (2 * bar.edge)
    arcs, width = partition(radius, widths, angle, degrees)
    ids = coordinates(bar.ne, arcs, width, 2 * len(widths))
    K, _ = assemble(bar, arcs, ids, extra)
    built = perf_counter()
    f = np.zeros(K.shape[1])
    end = ids[-1, 0, 0]
    f[end] = FORCE
    q = cho_solve_banded((factor(K), True), f)
    balance = np.linalg.norm(apply_band(K, q) - f) / abs(FORCE)
    if not balance < 1e-7:
        raise ArithmeticError(f"Unbalanced split preload {balance:g}.")
    loaded = perf_counter()
    G, sections = assemble(bar, arcs, ids, extra, q)
    ready = perf_counter()
    if gap is not None:
        group = through_gap(G, K, gap)
        vectors = np.where(ids < 0, 0, group.vectors[:-1, ids])
        return arcs, group, vectors
    mode = lowest(G, K, below=0.0, probe=True)
    if not mode.bound < mode.value < 0:
        raise ArithmeticError("Missing full-circle first-load bracket.")
    scale = radius * TAU / 1000
    return dict(
        columns=width,
        coordinates=len(q),
        band_bytes=3 * K.nbytes,
        kip=-1000 / mode.value,
        lower_kip=-1000 / mode.bound,
        balance=balance,
        residual=mode.residual,
        factorizations=mode.factorizations,
        products=mode.products,
        shortening=-q[end],
        section_kip=scale * sum(s for _, s in sections),
        land_kip=[scale * s for k, s in sections if k is not None],
        assemble_s=built - start,
        preload_s=loaded - built,
        geometric_s=ready - loaded,
        search_s=perf_counter() - ready,
    )


def common(case, widths, order, *, angle=0.0, gap=None, fit=COARSE):
    start = perf_counter()
    base = cylinder(case, widths, angle)
    model = base.fourier(range(order + 1), enrichment=fit)
    if model.repeats != 1:
        raise ValueError("Use one named land per physical strip.")
    estimate = families.direct_bytes(model, {0: model.orders})
    if estimate > families.DIRECT_LIMIT:
        raise MemoryError(f"Three full-circle bands require {estimate} bytes.")
    built = perf_counter()
    state = model.solve(INCREMENT, geometry="linear")
    loaded = perf_counter()
    if gap is not None:
        group = at_load(state, range(order + 1), gap, extract=True)[0]
        return base._mesh, group
    mode = state.linear_buckling(orders=range(order + 1))
    ready = perf_counter()
    if mode.factor_interval is None:
        raise ArithmeticError("Missing common first-load bracket.")
    section = state.pickup("wall", u=0.5)
    return dict(
        columns=model.width,
        coordinates=mode.families[0].coordinates,
        band_bytes=estimate,
        kip=1000 * mode.factor,
        lower_kip=1000 * mode.factor_interval[0],
        balance=mode.equilibrium_residual,
        residual=mode.residual,
        factorizations=mode.families[0].factorizations,
        products=mode.products,
        shortening=-state.displacements[-1, 0],
        section_kip=sum(section["land_force"] + section["acreage_force"]) / 1000,
        land_kip=(section.sort("region")["land_force"] / 1000).to_list(),
        prepare_s=built - start,
        preload_s=loaded - built,
        search_s=ready - loaded,
        recover_s=perf_counter() - ready,
    )


def measure(name, method, elements=24, angle=0.0, *, fit=COARSE):
    start = perf_counter()
    case = Case(elements=elements)
    try:
        if isinstance(method, int):
            data = common(case, WIDTHS[name], method, angle=angle, fit=fit)
        else:
            data = split(case, WIDTHS[name], method, angle=angle)
    except (ArithmeticError, RuntimeError, MemoryError, ValueError, np.linalg.LinAlgError) as exc:
        data = dict(status="unresolved", diagnostic=str(exc))
    return dict(
        drawing=name,
        method=method,
        elements=elements,
        angle=angle,
        total_s=perf_counter() - start,
        **data,
    )


def compare(name, gap_kip, degrees=(6, 14), order=24, *, elements=24, angle=0.0, fit=COARSE):
    case = Case(elements=elements)
    widths = WIDTHS[name]
    gap = gap_kip / 1000
    arcs, ref, split_modes = split(case, widths, degrees, gap=gap, angle=angle)
    mesh, group = common(case, widths, order, gap=gap, angle=angle, fit=fit)
    if not group.count or group.count != len(ref.values) - 1:
        raise ArithmeticError(
            f"Real counts differ or vanish at {group.count} and {len(ref.values) - 1}."
        )
    common_modes = group.amplitudes[:-1].reshape(group.count, elements + 1, 6, -1)
    radial = [[], []]
    land = [[], []]
    for arc in arcs:
        # Include the ends of the compact panel supports in both rules.
        cuts = (np.array(group.space.breaks) - arc.start) % TAU
        cuts = np.r_[0, np.sort(cuts[(cuts > 1e-12) & (cuts < arc.length - 1e-12)]), arc.length]
        u, w = roots_legendre(max(24, arc.degree + 4))
        h = np.diff(cuts) / 2
        x = (cuts[:-1, None] + h[:, None] * (u + 1)).ravel()
        weights = np.sqrt((h[:, None] * w / TAU).ravel())
        for i, (vec, basis) in enumerate(
            (
                (split_modes[..., arc.columns], arc.basis(x / arc.length)),
                (common_modes, group.space.at(x + arc.start)),
            )
        ):
            q = vec @ (basis[:, 0].T * weights)
            local_q = np.concatenate((q[:, :-1], q[:, 1:]), axis=2)
            v = np.einsum("eqji,meit->meqjt", mesh.shape[:, :, 0], local_q, optimize=True)
            v *= np.sqrt(mesh.weights)[None, :, :, None, None]
            radial[i].append(v[:, :, :, 1].reshape(group.count, -1))
            if arc.strip is not None:
                land[i].append(float(np.sum(v**2)))
    a, b = (np.concatenate(columns, axis=1).T for columns in radial)
    if min(np.linalg.matrix_rank(a), np.linalg.matrix_rank(b)) != group.count:
        raise ArithmeticError("Unresolved radial subspace.")
    return dict(
        real=group.count,
        split_kip=(-1000 / ref.values).tolist(),
        common_kip=(-1000 / group.spectrum.values).tolist(),
        split_motion=land[0],
        common_motion=land[1],
        motion_error=max(abs(np.array(land[1]) / land[0] - 1)),
        min_squared_cosine=overlap(a, b)[1],
    )


def groups(*, cheaper=False):
    for name, gap in (("single", 3004), ("altered", 2992), ("repeated", 2698)):
        if cheaper and name == "repeated":
            continue
        trials = [((6, 14), 24), ((8, 20), 24)]
        if cheaper:
            trials = [((4, 10), 24), ((5, 12), 24), ((8, 20), 12), ((8, 20), 18)]
        for degrees, order in trials:
            try:
                data = compare(name, gap, degrees, order)
            except (
                ArithmeticError,
                RuntimeError,
                MemoryError,
                ValueError,
                np.linalg.LinAlgError,
            ) as exc:
                data = dict(status="unresolved", diagnostic=str(exc))
            emit(drawing=name, order=order, gap_kip=gap, degrees=degrees, **data)


def sweep():
    for name in ("single", "altered", "repeated"):
        for method in ((6, 14), (8, 20), (10, 28), 24, 36):
            emit(**measure(name, method))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=("groups", "sweep", "cheaper"))
    suite = parser.parse_args().suite
    if suite == "sweep":
        sweep()
    else:
        groups(cheaper=suite == "cheaper")
