"""Bind stage drawings, fixtures and retained results in tensyl.study/v1."""

from __future__ import annotations

from dataclasses import asdict

import numpy as np

import tensyl as ts
from tensyl.shells.analysis.capability import search_reading
from tensyl.shells.results.probe import readings
from tensyl.study import schema as spec
from tensyl.study.model import PreparedStudy, orders

# One pound-force accelerates one pound-mass at standard gravity.
# NIST SP 811 Appendix B.8, g_n=9.80665 m/s², inch=0.0254 m exactly.
_GC = 9.80665 / 0.0254


def _arguments(item):
    args = item.model_dump()
    if isinstance(item, spec.Interface):
        args["arcs"] = tuple((k, ts.Attachment(**_arguments(a))) for k, a in item.arcs.items())
    if args.get("pattern") is not None:
        args["pattern"] = ts.Pattern(**args["pattern"])
    return args


def _law(item):
    if isinstance(item, ts.Attachment):
        if item.arcs:
            return {"arcs": {k: _law(a) for k, a in item.arcs}}
        data = asdict(item)
        data.pop("arcs")
        return data
    return asdict(item)


def mounts(items):
    out = {}
    for k, s in items.items():
        if isinstance(s, str):
            out[k] = ts.Edge.clamped() if s == "clamped" else ts.Edge()
        else:
            kind = ts.Attachment if isinstance(s, spec.Interface) else ts.Edge
            out[k] = kind(**_arguments(s))
    return out


def prepare_stage(study, parts):
    g = study.stage
    rings = {
        k: ts.Ring(
            *v.ends,
            radius=v.radius,
            attachments={p: ts.Attachment(**_arguments(a)) for p, a in v.attachments.items()},
        )
        for k, v in g.rings.items()
    }
    cavities = {k: ts.Cavity(*v.parts, seals=v.seals) for k, v in g.cavities.items()}
    stage = ts.Assembly(parts, rings=rings, cavities=cavities)
    base = stage.prepare(supports=mounts(g.supports), quadrature=study.quadrature)
    basis = orders(g.orders)
    return (
        base
        if basis == (0,)
        else base.fourier(
            basis,
            enrichment=g.enrichment,
            loads=tuple(ts.Action(**_arguments(a)) for c in g.cases.values() for a in c.loads),
        )
    )


def _face(f):
    if isinstance(f, spec.Inventory):
        return ts.Fill(**f.model_dump())
    if isinstance(f, spec.Samples):
        return ts.Profile(**f.model_dump())
    if isinstance(f, spec.Face):
        return ts.Pressure(
            **f.model_dump(exclude={"head", "profile"}),
            head=_face(f.head),
            profile=_face(f.profile),
        )
    return f


def _hardware(bound, j, *, solve):
    model = bound.model
    if j.preload is not None and j.preload not in bound.cases:
        raise ValueError(f"Unknown preload {j.preload}.")
    case = bound.cases.get(j.preload)
    loads = bound.loads.get(j.preload, ())
    if j.parts is not None:
        selection = model.assembly.isolate(*j.parts)
        if j.extract:
            if j.supports is not None:
                raise ValueError("Choose extraction or explicit cut supports.")
            if solve:
                selected = orders(j.orders) or ()
                if model.patterned or model.width > 1 or any(a.pattern or a.order for a in loads):
                    # An installed equilibrium may have sparse symmetry orders.
                    # Start on the first complete perturbation window so that
                    # both reductions use the same installed loads.
                    if not selected:
                        from tensyl.shells.analysis._refinement import _cutoffs
                        from tensyl.shells.analysis.accuracy import limits

                        required = max([model.orders[-1], *(a.order for a in loads)])
                        first = _cutoffs(limits(j.controls), required, coupled=True)[0]
                        selected = range(first + 1)
                    model = model.fourier(sorted(set(selected) | {0}))
                state = model.solve(case, loads=loads)
                model = model.extract(*j.parts, state=state, orders=selected)
                case, loads = None, ()
            elif case is not None:
                model.boundary.check(case)
        else:
            model = selection.prepare(
                supports=mounts(j.supports or {}), quadrature=model.quadrature
            ).fourier(model.orders)
    elif j.extract or j.supports is not None:
        raise ValueError("Name the parts to isolate.")
    test = (ts.DeltaPressure if isinstance(j.test, spec.Differential) else ts.Action)(
        **_arguments(j.test)
    )
    if not j.extract or solve:
        model.fixture(test, preload=case, preload_loads=loads)
    return model, case, loads, test


def bind(study, sections, model):
    cases = {}
    loads = {}
    for key, c in study.stage.cases.items():
        args = c.model_dump(exclude={"cavities", "walls", "loads"})
        if study.units == "in-lbf":
            args["acceleration"] /= _GC
        cases[key] = ts.Case(
            name=key,
            cavities={k: _face(v) for k, v in c.cavities.items()},
            walls={k: _face(v) for k, v in c.walls.items()},
            **args,
        )
        loads[key] = tuple(ts.Action(**_arguments(v)) for v in c.loads)
    probes = {}
    for name, p in study.probes.items():
        if p.part not in model.assembly.parts or (
            p.region
            and p.region not in ("acreage", *(b.name for b in model.assembly.parts[p.part].regions))
        ):
            raise ValueError(f"Unknown stage probe location {name}.")
        probes[name] = (ts.Peak if isinstance(p, spec.Extremum) else ts.Probe)(**p.model_dump())
    bound = PreparedStudy(study, sections, model, model, cases, loads, probes, {})
    for key, j in study.jobs.items():
        try:
            if j.kind == "service":
                if j.absolute and (model.width > 1 or not j.absolute.keys() <= probes.keys()):
                    raise ValueError(
                        "Set absolute tolerances for named probes on automatic solves."
                    )
                if j.accuracy is not None and model.width > 1:
                    raise ValueError("Choose stage.orders or service accuracy.")
                if j.case not in cases or not j.angles:
                    raise ValueError("Choose an existing stage case and inspection angles.")
                model.boundary.prepare(cases[j.case])
                if model.width > 1 or not any(a.order for a in loads[j.case]):
                    model._actions(loads[j.case])
                else:
                    model.fourier(sorted({0, *(a.order for a in loads[j.case])}))._actions(
                        loads[j.case]
                    )
            else:
                if j.orders is not None and j.accuracy is not None:
                    raise ValueError("Choose capability orders or accuracy.")
                _hardware(bound, j, solve=False)
                if j.orders is not None and not set(model.orders) <= set(orders(j.orders)) | {0}:
                    raise ValueError("Include all equilibrium orders.")
        except (ValueError, KeyError) as exc:
            raise ValueError(f"jobs.{key} — {exc}") from exc
    return bound


def describe(bound):
    m = bound.model
    return dict(
        mass=m.assembly.mass,
        parts={
            k: dict(elements=s.elements, area=s.area, length=s.length, mass=s.mass)
            for k, s in m.assembly.parts.items()
        },
        axisymmetric_free_dofs=m.coordinates.restriction((0,))[0].shape[1],
        equilibrium_orders=m.orders,
        faces=m.layout.faces,
        unassigned_gaps=m.boundary.gaps,
        volumes=m.layout.volumes,
        rings=m.layout.rings,
        cuts=m.layout.cuts,
        origins=m.layout.origins,
        points=m.layout.points,
        sign="Positive x forward. Positive differential along hoop cross meridian. Branch on ring.",
        moment_reference="Undeformed ring center",
        fixtures={
            k: _fixture(bound, j) for k, j in bound.study.jobs.items() if j.kind == "capability"
        },
    )


def _fixture(bound, j):
    if j.extract:
        return dict(extract=j.parts, reference=j.preload)
    m, c, loads, test = _hardware(bound, j, solve=False)
    return m.fixture(test, preload=c, preload_loads=loads)


def _point(p):
    if p is None:
        return None
    state = p.state
    return dict(
        factor=p.factor,
        load=p.load,
        residual=state.residual,
        losses=p.losses,
        pressure={
            part: state.pressure(part, u=np.array([0.25, 0.5, 0.75]))
            for part in state.model.assembly.parts
        },
        pressure_stations=[0.25, 0.5, 0.75],
        axial=state.evaluation.work.axial,
        thrust=state.evaluation.work.thrust,
        inertia=state.evaluation.work.inertia,
        reactions={name: state.connection(name).reaction for name in state.model.layout.rings},
    )


def execute(bound, job, objects, checks, key, data):
    if job.kind == "service":
        state = bound.model.solve(
            bound.cases[job.case],
            loads=bound.loads[job.case],
            steps=job.steps,
            probes=bound.probes,
            absolute=job.absolute,
            accuracy=job.controls,
        )
        objects[key] = state
        data.update(
            basis=state.model.space.record(),
            equilibrium_orders=state.model.orders,
            convergence=state.convergence,
        )
        if state.convergence and not state.convergence.complete:
            data["status"] = "partial"
        probes, locations = readings(bound.probes, state)
        joints = {}
        for name in state.model.layout.rings:
            j = state.connection(name)
            joints[name] = dict(
                radius=j.radius,
                totals=j.totals().to_dicts(),
                pads=j.pads().to_dicts(),
                resultants=j.resultant().to_dicts(),
                distribution=j.at(theta=job.angles).to_dicts(),
                balance=j.balance(),
                reaction=j.reaction,
                applied=j.applied,
                coefficients=j.force,
            )
        data.update(
            case=job.case,
            residual=state.residual,
            iterations=state.iterations,
            connections=joints,
            liquids={k: dict(**asdict(v), mass=v.mass) for k, v in state.liquids.items()},
            axial=state.evaluation.work.axial,
            thrust=state.evaluation.work.thrust,
            inertia=state.evaluation.work.inertia,
            pressure={
                k: state.pressure(k, u=[0.25, 0.5, 0.75]) for k in state.model.assembly.parts
            },
            pressure_stations=[0.25, 0.5, 0.75],
            probes=probes,
            peak_locations=locations,
            resolution=state.resolution(),
            findings=state.findings,
        )
        if job.wrt is not None:
            data["derivatives"] = state.linearize(bound.probes, wrt=job.wrt).table().to_dicts()
        if job.strength:
            data["strength"] = state.strength().to_dicts()
        return
    model, case, loads, test = _hardware(bound, job, solve=True)
    run = model.capability(
        test,
        orders=orders(job.orders),
        accuracy=job.controls,
        method=job.method,
        steps=job.steps,
        tolerance=job.tolerance,
        continuation=job.continuation,
        required=job.required,
        preload=case,
        preload_loads=loads,
    )
    objects[key] = run
    modes = []
    for m in run.modes:
        mode = dict(
            orders=m.orders,
            residual=m.residual,
            left_residual=m.left_residual,
            work=m.work,
            peaks=m.peaks,
            participation=m.participation,
            relative={k: dict(real=v.real, imag=v.imag) for k, v in m.relative.items()},
            cluster=m.clustered,
        )
        if m.space:
            mode["basis"] = m.space.record()
        if job.shape:
            mode.update(real=m.amplitude.real, imag=m.amplitude.imag)
        modes.append(mode)
    data.update(
        method=run.method,
        outcome=run.status,
        convergence=run.convergence,
        **search_reading(run.convergence),
        diagnostic=run.diagnostic,
        preload=job.preload,
        critical=run.critical,
        prediction=run.prediction,
        bound=run.bound,
        required=run.required,
        requirement=run.requirement,
        bracket=run.bracket,
        findings=run.findings,
        fixture=run.fixture,
        orders=run.orders,
        modes=modes,
        history=run.history,
        rejected=run.rejected,
        last_stable=_point(run.last_stable),
        event=_point(run.event),
        turns=[_point(v) for v in run.turns],
        later=[_point(v) for v in run.later],
    )
    if run.status in ("unresolved", "invalid_inventory"):
        data["status"] = "partial"


def capture_stage(model, id, units, materials, walls, parts, cases, loads, probes, jobs):
    from tensyl.study.model import prepare

    if model.restraint is not None:
        raise ValueError("Capture the installed stage with an extraction job.")
    g = model.assembly
    rings = {
        k: dict(
            ends=list(r.ends),
            radius=r.radius,
            attachments={e: _law(s) for e, s in r.attachments.items()},
        )
        for k, r in g.rings.items()
    }
    cavities = {k: asdict(c) for k, c in g.cavities.items()}
    inputs = {}
    actions = dict(loads or {})
    for c in cases:
        if c.name in inputs:
            raise ValueError("Duplicate case name.")
        c, forces = model.resolve(c, actions.pop(c.name, ()))
        if c.pressure or c.pressure_gradient or c.axial_force or c.extension or c.caps:
            raise ValueError("Use stage load definitions.")
        row = {
            k: v for k, v in asdict(c).items() if k != "loads" and k in spec.StageCase.model_fields
        }
        if units == "in-lbf":
            row["acceleration"] *= _GC
        inputs[c.name] = dict(**row, loads=[asdict(a) for a in forces])
    if actions:
        raise ValueError("Unknown stage loads.")
    if jobs is None:
        jobs = {k: dict(kind="service", case=k) for k in inputs}
    stage = dict(
        rings=rings,
        cavities=cavities,
        supports={k: _law(s) for k, s in model.supports.items()},
        orders=list(model.orders),
        enrichment=model.enrichment,
        cases=inputs,
    )
    from tensyl.study.runner import _plain

    result = spec.parse(
        _plain(
            dict(
                format="tensyl.study/v1",
                id=id,
                units=units,
                materials=materials,
                walls=walls,
                parts=parts,
                quadrature=model.quadrature,
                stage=stage,
                probes={k: asdict(v) for k, v in (probes or {}).items()},
                jobs=jobs,
            )
        )
    )
    prepare(result)
    return result
