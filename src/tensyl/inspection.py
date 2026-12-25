"""Self-contained inspection of sampled shell fields and relative mode shapes."""

from __future__ import annotations

import base64
import json
from importlib.resources import files
from pathlib import Path
from typing import TYPE_CHECKING, Literal

import numpy as np

if TYPE_CHECKING:
    from tensyl.shells.analysis._coupled_path import CoupledBuckling
    from tensyl.shells.analysis.coupled import HarmonicSolution
    from tensyl.shells.analysis.cyclic import CyclicStability
    from tensyl.shells.analysis.path_stability import PathBuckling
    from tensyl.shells.analysis.prestress import LinearBuckling
    from tensyl.shells.analysis.stability import BucklingResult
    from tensyl.shells.results.solution import Solution


def _pack(a):
    """Preserve all stored double precision samples including the two sides of a node."""
    values = np.asarray(a, dtype="<f8")
    if not np.isfinite(values).all():
        raise ValueError("Inspect nonfinite values in the solution before exporting fields.")
    return base64.b64encode(values.tobytes()).decode("ascii")


def _field(view, label, group, key, unit, *, feature=None):
    code = key if feature is None else json.dumps([key, *feature])
    view["fields"].setdefault(code, dict(key=key, label=label, group=group, unit=unit))
    return code


def _tile_views(view, name, samples, fields, missing):
    """Collect the one-sided arcs with identical meridional coordinates."""
    groups = {}
    for sample, values in zip(samples, fields, strict=True):
        for i, u in enumerate(sample.u[..., 0]):
            groups.setdefault(tuple(u), []).append((sample, i, values))
    for u, rows in sorted(groups.items()):
        rows.sort(key=lambda row: np.mean(row[0].theta[row[1]]))
        sample, i, _ = rows[0]
        theta = np.concatenate([s.theta[j] for s, j, _ in rows], axis=-1)
        part: dict = dict(
            name=name,
            u=u,
            x=sample.x[i, :, 0],
            r=sample.radius[i, :, 0],
            angles=theta.shape[-1],
            theta=_pack(theta),
            missing=missing,
            regions=[s.region for s, _, _ in rows for _ in range(s.theta.shape[-1])],
            region_fields={s.region: list(values) for s, _, values in rows},
            values={},
        )
        for key in dict.fromkeys(k for _, _, values in rows for k in values):
            part["values"][key] = _pack(
                np.concatenate(
                    [v[key][j] if key in v else np.zeros_like(s.theta[j]) for s, j, v in rows],
                    axis=-1,
                )
            )
        view["parts"].append(part)
        view["angles"] = max(view["angles"], part["angles"])


def _solution(view, state, count, angles):
    from tensyl.shells.results.sampling import base_model

    base = base_model(state)
    view.update(
        kind="field",
        case=state.case,
        geometry=state.geometry,
        residual=state.residual,
        equilibrium_positive=state.positive_definite,
        repeats=getattr(state.model, "repeats", 1),
        convergence=getattr(state, "convergence", None),
        orders=getattr(state.model, "orders", (0,)),
        resolution=state.resolution(samples_per_element=count, angles=angles),
        samples=count,
    )
    view["angles"] = 0
    for name in base.assembly.parts:
        from tensyl.shells.drawing.lands import tiled

        shell = base.assembly.parts[name]
        land = shell.regions[0] if shell.regions else None
        zones = (*(b.name for b in shell.regions), "acreage") if land else (None,)
        samples = [
            state.sample(name, samples_per_element=count, angles=angles, region=region)
            for region in zones
        ]
        ref = samples[0]
        values = {}
        missing = []
        fields = []
        for sample in samples:
            absent = []
            fields.append(_fields(view, sample, absent))
            prefix = f"{sample.region} · " if sample.region else ""
            missing.extend(prefix + k for k in absent)
        if tiled(shell):
            _tile_views(view, name, samples, fields, missing)
            continue
        part: dict = dict(
            name=name,
            x=ref.x[..., 0].ravel(),
            r=ref.radius[..., 0].ravel(),
            u=ref.u[..., 0].ravel(),
            values=values,
            missing=missing,
            angles=sum(s.theta.shape[-1] for s in samples),
        )
        view["angles"] = max(view["angles"], part["angles"])
        view["parts"].append(part)
        if land is None:
            values.update({k: _pack(v) for k, v in fields[0].items()})
            continue
        # Interleave the closed intervals of each strip and the acreage
        # following it. Keep *both* limits, including the sector seam.
        copies = land.count // view["repeats"]
        part["theta"] = _zip_regions(copies, [s.theta for s in samples])
        part["regions"] = [
            s.region for s in samples for _ in range(s.theta.shape[-1] // copies)
        ] * copies
        part["region_fields"] = {
            s.region: list(keys) for s, keys in zip(samples, fields, strict=True)
        }
        for k in dict.fromkeys(code for keys in fields for code in keys):
            # Missing features occupy a masked slot. No user-visible
            # zero is substituted for a rib on the plain land.
            values[k] = _zip_regions(
                copies,
                [
                    items[k] if k in items else np.zeros_like(s.theta)
                    for s, items in zip(samples, fields, strict=True)
                ],
            )
        sides = np.arange(len(part["u"])) % count == count - 1
        ratios = np.empty(sides.size)
        for left in (True, False):
            mask = sides == left
            table = state.pickup(name, u=part["u"][mask], side="left" if left else "right")
            ratios[mask] = table["pickup"].to_numpy()
        part["pickup"] = ratios


def _zip_regions(copies, arrays):
    strips = [a.reshape(-1, copies, a.shape[-1] // copies) for a in arrays]
    return _pack(np.concatenate(strips, axis=-1))


def _fields(view, s, missing):
    from tensyl.shells.results.strength import _metrics

    values = {}
    for k, key in enumerate(("axial", "radial", "circumferential")):
        _field(view, key.capitalize(), "Translation", key, "displacement")
        values[key] = s.displacement[..., k]
    if (
        view["case"].stage_inputs
        or view["case"].caps
        or view["case"].pressure
        or view["case"].pressure_gradient
    ):
        _field(view, "Pressure", "Loading", "pressure", "pressure")
        values["pressure"] = s.pressure
    for k, component in enumerate(("11", "22", "12")):
        for label, field, unit in (
            ("Strain", s.strain, "strain"),
            ("Curvature", s.curvature, "curvature"),
        ):
            key = label.lower() + component
            text = {
                ("Strain", "12"): "Engineering shear",
                ("Curvature", "12"): "Engineering twist",
            }.get((label, component), label + " " + component)
            _field(view, text, "Kinematics", key, unit)
            values[key] = field[..., k]
    for (feature, index, label, fiber, _, _, key), field in _metrics(s, "wall", missing):
        if feature == "section":
            code = _field(view, key, "Section", key, "line" if key[0] == "N" else "moment")
        else:
            unit = {"axial_force": "force", "torque": "couple", "bending_moment": "couple"}.get(
                key, "stress"
            )
            group = "Ply" if feature == "layer" else "Member"
            title = f"{group} {index + 1}" + (f" · {label}" if label else "")
            measure = {
                "sigma11": "σ₁₁",
                "sigma22": "σ₂₂",
                "tau12": "τ₁₂",
                "von_mises": "von Mises",
            }.get(key, key.replace("_", " "))
            code = _field(
                view,
                f"{title} / {fiber} / {measure}",
                group,
                key,
                unit,
                feature=(feature, index, label, fiber),
            )
        values[code] = field
    return values


def _mode(view, result, mode, *, family=None):
    from tensyl.shells.analysis.path_stability import PathBuckling
    from tensyl.shells.analysis.prestress import LinearBuckling

    assembly = mode._mesh.assembly
    if family is not None:
        lower = upper = None
        method = "family"
        view.update(
            family=family,
            at=f"Family {family}",
            ratio=mode.ratio,
            governing=result.family == family,
        )
    elif isinstance(result, PathBuckling):
        lower = result.before.factor
        upper = result.after.factor if result.after else None
        method = "path"
    elif isinstance(result, LinearBuckling):
        lower = upper = None
        method = "frozen"
    else:
        lower, upper = result.lower, result.upper
        method = "updated"
    coupled = hasattr(mode, "coefficients")
    if coupled:
        orders = mode.orders
        coefficients = mode.coefficients
        order = mode.dominant_order
    else:
        order = mode.order
        orders = (0, order) if order else (0,)
        shape = mode.shape
        coefficients = (
            np.stack((np.zeros_like(shape.real), shape.real, -shape.imag), axis=-1)
            if order
            else shape.real[..., None]
        )
    view.update(
        kind="mode",
        coupled=coupled,
        case=result.increment if family is None else result.case,
        preload=getattr(result, "preload", None),
        method=method,
        search=result.status if family is None else f"family {family}",
        lower=lower,
        upper=upper,
        factor=result.factor if family is None else None,
        order=order,
        orders=orders,
        trial=getattr(result, "orders", orders),
        equilibrium_residual=getattr(mode, "equilibrium_residual", None),
        residual=mode.residual,
        resolution=mode.resolution(),
        repeats=1,
        samples=0,
        angles=max(96, 16 * max(orders)),
    )
    for key in ("radial", "axial", "circumferential", "magnitude"):
        _field(view, key.capitalize(), "Relative motion", key, "relative")
    _mode_basis(view, getattr(mode, "_space", None))
    start = 0
    for name, shell in assembly.parts.items():
        points = assembly.at(name, u=shell.stations)
        stop = start + shell.elements
        view["parts"].append(
            dict(
                name=name,
                u=shell.stations,
                x=points.x,
                r=points.radius,
                coefficients=_pack(coefficients[start : stop + 1]),
                missing=[],
            )
        )
        start = stop


def _mode_basis(view, space):
    if space and space.knots:
        theta = np.arange(view["angles"]) * (2 * np.pi / view["angles"])
        view.update(columns=space.width, basis=_pack(space.at(theta)[:, 0]), angular=space.record())


def _views(name, result, samples=4, angles=None):
    from tensyl.shells.analysis._coupled_path import CoupledBuckling
    from tensyl.shells.analysis.cyclic import CyclicStability
    from tensyl.shells.analysis.path_stability import PathBuckling
    from tensyl.shells.analysis.prestress import LinearBuckling
    from tensyl.shells.analysis.stability import BucklingResult
    from tensyl.shells.results.sampling import FieldQueries

    def blank():
        return dict(name=name, fields={}, parts=[])

    if isinstance(result, CyclicStability):
        families = []
        for k, mode in result.modes.items():
            view = blank()
            _mode(view, result, mode, family=k)
            families.append(view)
        return families
    if isinstance(result, FieldQueries):
        view = blank()
        _solution(view, result, samples, angles)
        return [view]
    if isinstance(result, (BucklingResult, PathBuckling)):
        modes = result.modes
    elif isinstance(result, CoupledBuckling):
        modes = (result.upper_check,) if result.upper_check is not None else ()
    elif isinstance(result, LinearBuckling):
        modes = (result,)
    else:
        raise TypeError("Supply shell solutions or buckling searches.")
    if not modes:
        view = blank()
        if isinstance(result, PathBuckling):
            _solution(view, result.before.solution(), samples, angles)
            view.update(search=result.status, lower=result.before.factor)
        else:
            _solution(view, result.lower_state, samples, angles)
            view.update(search=result.status, lower=result.lower)
        return [view]
    out = []
    for mode in modes:
        view = blank()
        _mode(view, result, mode)
        out.append(view)
    return out


def _save(path, title, units, views, report):
    from tensyl.study.runner import _plain

    path = Path(path)
    if path.suffix.lower() not in (".html", ".htm"):
        raise ValueError("Choose an .html file to keep the model and report distinct.")
    if units not in ("SI", "in-lbf"):
        raise ValueError("Choose units='SI' or 'in-lbf'.")
    if not isinstance(title, str) or not title.strip():
        raise ValueError("Give the inspection a nonempty title.")
    data = dict(title=title, units=units, views=_plain(views), report=report)
    payload = json.dumps(data, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    assets = files("tensyl").joinpath("inspector")

    def read(name):
        return assets.joinpath(name).read_text(encoding="utf-8")

    page = (
        read("index.html")
        .replace("/*style*/", read("style.css"))
        .replace("/*plot*/", read("projection.js"))
        .replace("/*viewer*/", read("viewer.js"))
        .replace("/*data*/", payload)
    )
    path.write_text(page, encoding="utf-8")
    return path


def _stage_mode(name, run, point, mode):
    """Expand the retained nodal displacement on each physical branch."""
    from tensyl.shells.element._mesh import interpolate

    model = point.state.model
    mesh = model._mesh
    orders = tuple(sorted(set(mode.orders) | {0}))
    q = mode.amplitude
    a = np.zeros((len(q), mode.space.width if mode.space else 2 * len(orders) - 1))
    if mode.space and mode.space.knots:
        a[:, mode.space.core :: 2] = q[:, len(mode.orders) :].real
        a[:, mode.space.core + 1 :: 2] = -q[:, len(mode.orders) :].imag
    for j, n in enumerate(mode.orders):
        i = orders.index(n)
        if n:
            a[:, 2 * i - 1] = q[:, j].real
            a[:, 2 * i] = -q[:, j].imag
        else:
            a[:, 0] = q[:, j].real
    samples = np.einsum("eqij,ejn->eqin", mesh.shape[:, :, 0], q[mesh.indices])
    energy = np.einsum("eq,eqin->n", mesh.weights, abs(samples) ** 2)
    energy = energy[: len(mode.orders)]
    energy *= np.where(np.array(mode.orders) == 0, 1.0, 0.5)
    dominant = mode.orders[int(energy.argmax())]
    view: dict = dict(
        name=name,
        fields={},
        parts=[],
        kind="mode",
        coupled=len(mode.orders) > 1,
        case=point.state.case,
        method="frozen" if run.method == "linear" else "updated",
        search=run.status,
        order=dominant,
        orders=orders,
        trial=run.orders,
        factor=point.factor if run.event else None,
        equilibrium_residual=point.state.residual,
        residual=mode.residual,
        resolution=mode.participation,
        repeats=1,
        samples=0,
        angles=max(96, 16 * max(orders)),
    )
    for key in ("radial", "axial", "circumferential", "magnitude"):
        _field(view, key.capitalize(), "Relative motion", key, "relative")
    _mode_basis(view, mode.space)
    for part, shell in model.assembly.parts.items():
        span = mesh.spans[part]
        # Evaluate the actual Hermite field between nodes. The independent
        # end slopes matter even when both rings are almost stationary.
        elements = np.arange(shell.elements)
        local = np.broadcast_to(np.linspace(0.0, 1.0, 7), (shell.elements, 7))
        _, shape, _ = interpolate(shell, elements, local)
        values = np.einsum("eqij,ejn->eqin", shape[:, :, 0], a[mesh.indices[span]])
        coeff = np.concatenate([values[:, :-1].reshape(-1, 3, a.shape[1]), values[-1, -1:]])
        u = np.r_[shell._parameter(elements, local)[:, :-1].ravel(), 1.0]
        points = model.assembly.at(part, u=u)
        view["parts"].append(
            dict(
                name=part,
                u=u,
                x=points.x,
                r=points.radius,
                coefficients=_pack(coeff),
                missing=[],
            )
        )
    return view


def _study(path, run):
    views = []
    for key, result in run.objects.items():
        job = run.bound.study.jobs[key]
        if job.kind == "service":
            views += _views(key, result)
        elif job.kind == "capability":
            point = result.event or result.last_stable
            if point is not None:
                views += _views(key, point.state)
                views.extend(_stage_mode(key, result, point, m) for m in result.modes)
        elif job.kind == "solve":
            views += _views(key, result, job.samples_per_element, job.angles)
        elif job.kind == "buckling":
            views += _views(key, result)
        elif job.kind == "trace":
            for i, point in enumerate(result.turns or (result.points[-1],), 1):
                label = f"Turn {i}" if result.turns else "Last step"
                field = _views(key, point.solution())[0]
                field.update(at=label, path_factor=point.factor)
                views.append(field)
        if key in run.checks:
            if job.kind == "buckling":
                for other in run.checks[key]:
                    for view in _views(key, other):
                        view.update(at="Competing", search="competing order")
                        views.append(view)
            else:
                views += _views(key, run.checks[key])
    return _save(path, run.report["id"], run.report["units"], views, run.report)


def write_html(
    path: str | Path,
    *results: Solution
    | HarmonicSolution
    | BucklingResult
    | CoupledBuckling
    | PathBuckling
    | LinearBuckling
    | CyclicStability,
    units: Literal["SI", "in-lbf"],
    title: str = "Shell analysis",
    samples_per_element: int = 4,
    angles: int | None = None,
) -> Path:
    """Export a standalone inspector for solved cases or buckling searches.

    Supply the unit system used in the solves. Inputs use m, N, kg or in,
    lbf, lbm. Only display values change scale. The readout snaps to
    computed samples including one-sided limits at meridional nodes.
    The mode drawing uses relative displacements. No physical mode amplitude
    or local failure load is inferred. For a study, Run.write_html also
    carries the input and its full JSON report.
    """
    if not results:
        raise ValueError("Include at least one solved case or buckling search.")
    views = []
    for result in results:
        case = getattr(result, "case", getattr(result, "increment", None))
        views += _views(getattr(case, "name", ""), result, samples_per_element, angles)
    return _save(path, title, units, views, None)
