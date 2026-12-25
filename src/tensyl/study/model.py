"""Bind named inputs to the same physical objects used by Python studies."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np

import tensyl as ts
from tensyl.study import schema as spec


def orders(selection):
    if selection is None:
        return None
    from tensyl.shells.system._fourier import orders_tuple

    raw = range(selection.through + 1) if isinstance(selection, spec.Through) else selection
    return orders_tuple(raw)


def _get(mapping, name, entity):
    if name not in mapping:
        raise ValueError(f"Unknown {entity} {name!r}. Choose from {tuple(mapping)}.")
    return mapping[name]


def _layer(item):
    builder = (
        ts.IsotropicMaterial if isinstance(item.material, spec.Metal) else ts.OrthotropicPlyMaterial
    )
    material = builder(**item.material.model_dump())
    return ts.PlateLayer(ts.Ply(material, item.thickness, item.angle, item.label), item.inward)


def _recoverable(item, data, context):
    # Keep the solver-neutral artifact unmodified. The same section
    # preparation checks integrated ply stress and member moduli on replay.
    cell = isinstance(data, ts.CanonicalUnitCell)
    skin = data.skin if cell else data
    if item.layers:
        skin = replace(skin, layers=tuple(_layer(layer) for layer in item.layers))
    if item.profiles:
        if not cell or len(item.profiles) != len(data.members):
            raise ValueError("Supply one profile or null per member of a canonical cell.")
        members = []
        for m, profile in zip(data.members, item.profiles, strict=True):
            if profile is not None:
                geometry = ts.BeamProfile(**profile.model_dump())
                m = replace(m, section=replace(m.section, profile=geometry))
            members.append(m)
        data = replace(data, members=tuple(members))
    thermal = None
    if item.thermal is not None:
        thermal = ts.ThermalResultants(
            np.asarray(item.thermal.N_T),
            np.asarray(item.thermal.M_T),
            frame=data.frame,
            convention=data.convention,
        )
    return ts.prepare(replace(data, skin=skin) if cell else skin, context=context, thermal=thermal)


def _wall(item, materials, system):
    context = None
    if item.context is not None:
        scales = item.context.model_dump()
        if scales["min_radius"] == "flat":
            scales["min_radius"] = np.inf
        context = ts.ValidityContext(**scales)
    if isinstance(item, spec.Section):
        return _recoverable(item, item.data.to_tensyl(), context)
    if isinstance(item, spec.Import):
        from tensyl.io import from_schema

        data = from_schema(item.data)
        scales = ("m", "N", "kg", "K") if system == "SI" else ("in", "lbf", "lbm", "degF")
        units = item.data.get("units") or {}
        for key, expected in zip(("length", "force", "mass", "temperature"), scales, strict=True):
            if key in units and units[key] != expected:
                raise ValueError(f"Expected {expected} for {key} in a {system} study.")
        if not isinstance(data, (ts.CanonicalUnitCell, ts.ABDStiffness)):
            raise ValueError("Use an inline canonical_unit_cell or abd_stiffness artifact.")
        return _recoverable(item, data, context)
    m = _get(materials, item.material, "material")
    if isinstance(item, spec.Sheet):
        return ts.prepare(
            ts.Skin(thickness=item.thickness, material=m, offset=item.offset), context=context
        )
    return ts.prepare(
        ts.Orthogrid(
            material=m,
            skin_thickness=item.skin_thickness,
            total_height=item.total_height,
            side=item.side,
            stringers=ts.Ribs(**item.stringers.model_dump()),
            rings=ts.Ribs(**item.rings.model_dump()),
        ),
        context=context,
    )


_SURFACES = {
    "cylinder": ts.Cylinder,
    "head": ts.EllipsoidalHead,
    "cone": ts.ConicalFrustum,
    "sphere": ts.Sphere,
    "arc": ts.CircularArc,
}

_ACTIONS = {
    "lateral": ts.LateralForce,
    "moment": ts.BendingMoment,
    "torque": ts.Torque,
    "ring": ts.RingLoad,
}


def _surface(item):
    args = item.model_dump(exclude={"kind"})
    if item.kind == "cap":
        return ts.SphericalCap(item.radius, item.half_angle)
    return _SURFACES[item.kind](**args)


def _location(at):
    return ts.Joint(*at) if isinstance(at, list) else at


def _action(item):
    args = item.model_dump(exclude={"kind", "at"})
    if args.get("pattern") is not None:
        args["pattern"] = ts.Pattern(**args["pattern"])
    return _ACTIONS[item.kind](at=_location(item.at), **args)


def _assembly(study, sections):
    parts = {
        p.name: ts.Shell(
            surface=_surface(p.surface),
            section=_get(sections, p.wall, "wall"),
            elements=p.elements,
            cluster=p.cluster,
            regions=tuple(
                ts.Land(
                    name=name,
                    section=_get(sections, b.wall, "region wall"),
                    **b.model_dump(exclude={"wall"}),
                )
                for name, b in p.regions.items()
            ),
        )
        for p in study.parts
    }
    if study.stage is not None:
        from tensyl.study.stage import prepare_stage

        return prepare_stage(study, parts)
    boundaries: dict[Any, ts.Edge] = {}
    for support in study.supports:
        key = _location(support.at)
        if key in boundaries:
            raise ValueError(f"Duplicate support at {key!r}.")
        item = support.edge
        if item == "clamped":
            edge = ts.Edge.clamped()
        elif item == "free":
            edge = ts.Edge()
        else:
            edge = ts.Edge(**item.model_dump())
        boundaries[key] = edge
    return ts.Assembly(parts, pressure_offset=study.pressure_offset).prepare(
        start=boundaries.pop("start", None),
        end=boundaries.pop("end", None),
        supports={key: value for key, value in boundaries.items()},
        quadrature=study.quadrature,
    )


def _validate_target(base, probe, model):
    from tensyl.shells.results.probe import _FACE

    shell = _get(base.assembly.parts, probe.part, "probe part")
    section = shell.section
    labels = {b.name: b for b in shell.regions}
    if not labels and probe.region is not None:
        raise ValueError("Choose a region only on a part with longitudinal lands.")
    if isinstance(probe, ts.Peak):
        if labels and probe.region is None:
            raise ValueError("Choose region='land' or 'acreage' for a peak on this part.")
        if probe.region not in (None, "acreage"):
            section = _get(labels, probe.region, "region").section
        if probe.angles is not None:
            if model is base and probe.angles != 1:
                raise ValueError("Use one angle for an axisymmetric peak.")
            if model is not base and probe.angles < 4 * model.orders[-1] // model.repeats + 1:
                raise ValueError("Increase the peak angles to resolve the retained harmonics.")
        targets = probe._targets()
    else:
        radius = base.assembly.at(probe.part, u=probe.u).radius
        from tensyl.shells.drawing.lands import section_at

        section, _ = section_at(shell, shell.regions, probe.u, radius, probe.theta, probe.region)
        if model is not base and radius == 0.0:
            raise ValueError("Read coupled strains away from the pole.")
        targets = (probe,)
    if probe.quantity in _FACE or probe.quantity == "axial_stress":
        # A unit reading asks the actual section for the specified
        # feature and side. A supplied matrix may not carry a drawing.
        zero = section.evaluate(strain=np.zeros(3), curvature=np.zeros(3))
        if isinstance(probe, ts.Peak) and probe._all_members:
            probe._member_fields(zero)
        else:
            for target in targets:
                target._feature(zero)


def _sweep(base, job):
    count = len(job.dimensions)
    updates = {}
    available = base.dimensions
    for i, (name, values) in enumerate(job.dimensions.items()):
        _get(available, name, "dimension")
        part, _, dim = name.rpartition(".")
        a = np.asarray(values)
        if job.layout == "product":
            shape = [1] * count
            shape[i] = len(a)
            a = a.reshape(shape)
        updates.setdefault(part, {})[dim] = a
    parts = {}
    for part, axes in updates.items():
        wall = base.assembly.parts[part].section.wall
        ctor = ts.SkinSweep if isinstance(wall, ts.Skin) else ts.OrthogridSweep
        parts[part] = ctor(wall, **axes)
    return base.designs(parts)


@dataclass(slots=True)
class PreparedStudy:
    """A bound local study. Retain the drawing for replay and inspection."""

    study: spec.Study
    sections: dict[str, ts.PreparedSection]
    base: Any
    model: Any
    cases: dict[str, ts.Case]
    loads: dict[str, tuple]
    probes: dict[str, ts.Probe | ts.Peak]
    sweeps: dict[str, Any]

    @property
    def coupled(self) -> bool:
        return self.model is not self.base

    def candidate(self, job: str, index: int) -> spec.Study:
        """Export a single physical drawing for the sweep's original load cases.

        The index is the global candidate ID before filtering and sorting.
        The new study contains independent nonlinear jobs, one per case, with
        the same steps, tolerance, probes and order checks. No population is run.
        """
        from tensyl.study.capture import capture

        sweep = _get(self.sweeps, job, "sweep")
        settings = self.study.jobs[job]
        assert isinstance(settings, spec.Sweep)
        controls = settings.model_dump(include={"steps", "tolerance", "stability", "accuracy"})
        return capture(
            sweep.design(index),
            id=f"{self.study.id} / {job} / {index}",
            units=self.study.units,
            cases=[self.cases[name] for name in settings.cases],
            loads={name: self.loads[name] for name in settings.cases},
            probes=self.probes,
            jobs={name: dict(kind="solve", case=name, **controls) for name in settings.cases},
        )

    def _job(self, name, item):
        if item.accuracy is not None and self.coupled and not isinstance(item, spec.Buckling):
            raise ValueError("Choose prescribed harmonics or automatic accuracy.")
        if (
            isinstance(item, spec.Buckling)
            and item.accuracy is not None
            and item.orders is not None
        ):
            raise ValueError("Choose buckling orders or automatic accuracy.")
        if (
            isinstance(item, (spec.Solve, spec.Buckling))
            and item.solver == "krylov"
            and not self.coupled
        ):
            raise ValueError("Krylov equilibrium requires a coupled Fourier model.")
        if isinstance(item, spec.Solve):
            check = self._solve_job(item)
        elif isinstance(item, (spec.Buckling, spec.Trace)):
            check = self._path_job(item)
        else:
            self._sweep_job(name, item)
            return
        if item.cyclic and (
            not self.coupled
            or self.model.repeats < 2
            or not check
            or isinstance(item, spec.Solve)
            and item.stability is None
        ):
            raise ValueError(
                "Cyclic stability needs repeated nonlinear equilibrium and trial orders."
            )
        if self.coupled and check and not set(self.model.orders) <= set(check):
            raise ValueError("Stability must include every retained equilibrium order.")

    def _solve_job(self, item):
        if item.absolute and (self.coupled or not item.absolute.keys() <= self.probes.keys()):
            raise ValueError("Set absolute tolerances for named probes on automatic solves.")
        _get(self.cases, item.case, "case")
        check = orders(item.stability)
        if item.geometry == "linear" and (check or item.steps != 1):
            raise ValueError(
                "Linear equilibrium takes one step without an updated stability check."
            )
        if item.wrt is not None and (not self.probes or not item.wrt):
            raise ValueError("Derivatives require named probes and at least one variable.")
        for part in item.pickup:
            _get(
                {k: v for k, v in self.base.assembly.parts.items() if v.regions},
                part,
                "part with longitudinal lands",
            )
        extra = orders(item.check_orders)
        if extra and (not self.coupled or not set(self.model.orders) <= set(extra)):
            raise ValueError("check_orders requires a coupled model and all retained orders.")
        if item.linear_buckling is not None:
            check = orders(item.linear_buckling)
            if item.geometry != "linear" or 0 not in check:
                raise ValueError("Use linear geometry and include order zero for linear_buckling.")
        if item.equilibrium_tolerance != 1.0e-5 and not (
            extra or item.linear_buckling or (check and self.coupled)
        ):
            raise ValueError("Use equilibrium_tolerance with a wider force balance check.")
        return check

    def _path_job(self, item):
        _get(self.cases, item.increment, "increment")
        if item.preload is not None:
            _get(self.cases, item.preload, "preload")
        check = orders(item.orders)
        if not self.coupled and (item.angles is not None or item.equilibrium_tolerance != 1.0e-5):
            raise ValueError("Angular stability controls require a coupled equilibrium.")
        if (
            isinstance(item, spec.Buckling)
            and item.relative_gap is not None
            and (self.coupled or self.base.assembly.patterned or not check or 0 not in check)
        ):
            raise ValueError(
                "A competing order search requires axisymmetric equilibrium and order zero."
            )
        if isinstance(item, spec.Trace):
            if check and 0 not in check:
                raise ValueError("Include order zero to test the traced branch.")
            if check is None and (
                item.angles is not None
                or item.mode_shapes
                or item.equilibrium_tolerance != 1.0e-5
                or item.rtol != 1.0e-4
            ):
                raise ValueError("Supply orders to test stability along a trace.")
        elif item.wrt is not None:
            if not item.wrt:
                raise ValueError("Supply at least one variable for derivatives.")
            if self.coupled or self.base.assembly.patterned:
                raise ValueError(
                    "Critical derivatives currently require an axisymmetric equilibrium."
                )
        return check

    def _sweep_job(self, name, item):
        if self.coupled:
            raise ValueError("A sweep requires axisymmetric equilibrium.")
        if len(set(item.cases)) != len(item.cases):
            raise ValueError("Sweep case names must be unique.")
        for case in item.cases:
            _get(self.cases, case, "case")
        orders(item.stability)
        sweep = _sweep(self.base, item)
        if item.candidates is not None and (
            not item.candidates
            or len(set(item.candidates)) != len(item.candidates)
            or max(item.candidates) >= len(sweep)
        ):
            raise ValueError(f"Select unique candidate IDs between zero and {len(sweep) - 1}.")
        self.sweeps[name] = sweep
        return


def prepare(study: spec.Study) -> PreparedStudy:
    """Validate references, dimensions, supports and load actions without solving."""
    if not isinstance(study, spec.Study):
        raise TypeError("Pass a Study from read() or parse().")
    study = study.model_copy(deep=True)
    materials = {key: ts.IsotropicMaterial(**m.model_dump()) for key, m in study.materials.items()}
    sections = {}
    for key, wall in study.walls.items():
        try:
            sections[key] = _wall(wall, materials, study.units)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"walls.{key} — {exc}") from exc
    if not study.parts:
        return PreparedStudy(study, sections, None, None, {}, {}, {}, {})
    model = base = _assembly(study, sections)
    if study.stage is not None:
        from tensyl.study.stage import bind

        return bind(study, sections, model)
    if study.harmonics:
        h = study.harmonics
        model = base.fourier(
            orders=orders(h.orders),
            angles=h.angles,
            enrichment=h.enrichment,
            loads=tuple(_action(a) for c in study.cases.values() for a in c.loads),
        )
    cases = {}
    loads = {}
    for key, item in study.cases.items():
        try:
            case = ts.Case(name=key, **item.model_dump(exclude={"loads"}))
            base._check_case(case)
            cases[key] = case
            loads[key] = tuple(_action(a) for a in item.loads)
            if study.harmonics:
                model._layout(case)
                model._forces(case, loads[key])
        except (TypeError, ValueError) as exc:
            raise ValueError(f"cases.{key} — {exc}") from exc
    probes = {}
    for key, target in study.probes.items():
        try:
            constructor = ts.Peak if isinstance(target, spec.Extremum) else ts.Probe
            p = constructor(**target.model_dump())
            _validate_target(base, p, model)
            probes[key] = p
        except (ValueError, TypeError) as exc:
            raise ValueError(f"probes.{key} — {exc}") from exc
    bound = PreparedStudy(study, sections, base, model, cases, loads, probes, {})
    for key, job in study.jobs.items():
        try:
            bound._job(key, job)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"jobs.{key} — {exc}") from exc
    return bound
