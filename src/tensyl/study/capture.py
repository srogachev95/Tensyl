"""Freeze a prepared shell and its cases into an independently replayable study."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import asdict
from typing import TYPE_CHECKING, Literal

import tensyl as ts
from tensyl.io._wall import record
from tensyl.study import schema as spec
from tensyl.study.model import _ACTIONS, _SURFACES, prepare
from tensyl.study.schema import Study, parse

if TYPE_CHECKING:
    from tensyl.shells.drawing.loads import RingAction
    from tensyl.shells.model import Model


def _tag(values, collection, prefix):
    """Name physically identical drawings once, even after separate design changes."""
    for name, stored in collection.items():
        if stored == values:
            return name
    name = f"{prefix}{len(collection) + 1}"
    collection[name] = values
    return name


def _surface(surface):
    args = asdict(surface)
    args.pop("label", None)
    if isinstance(surface, ts.SphericalCap):
        return dict(kind="cap", radius=surface.radius, half_angle=surface.half_angle_rad)
    return dict(kind=_SURFACES_INVERSE[type(surface)], **args)


def _place(at):
    return [at.left, at.right] if isinstance(at, ts.Joint) else at


def _action(load):
    if type(load) not in _ACTIONS_INVERSE:
        raise TypeError("Use a RingLoad, BendingMoment, LateralForce or Torque.")
    args = asdict(load)
    args["at"] = _place(load.at)
    if isinstance(load, ts.RingLoad):
        args.update(cosine=list(load.cosine), sine=list(load.sine))
    return dict(kind=_ACTIONS_INVERSE[type(load)], **args)


_SURFACES_INVERSE = {value: key for key, value in _SURFACES.items()}
_ACTIONS_INVERSE = {value: key for key, value in _ACTIONS.items()}


def capture(
    model: Model | ts.Section,
    *,
    id: str,
    units: Literal["SI", "in-lbf"],
    cases: Iterable[ts.Case] = (),
    loads: Mapping[str, Iterable[RingAction]] | None = None,
    probes: Mapping[str, ts.Probe | ts.Peak] | None = None,
    jobs: Mapping[str, Mapping] | None = None,
) -> Study:
    """Save a wall or a shell model as a validated study.

    A wall alone is stored under wall1. Rebuild it with
    study.prepare(study.read(path)).sections["wall1"].

    Supply a consistent unit system. No conversion takes place. Pass loads by
    case name. Omitting jobs creates one nonlinear equilibrium per case. Pass
    named job dictionaries in the same format as a study file for other runs.
    The snapshot stores dimensions and actions, never Python code, callbacks,
    optimizer settings, warm starts or the states of a previous solution.
    """
    if isinstance(model, ts.Section):
        if tuple(cases) or loads or probes or jobs:
            raise ValueError("Supply a shell model for cases, loads, probes or jobs.")
        materials = {}
        wall = record(model, materials)
        result = parse(
            dict(
                format="tensyl.study/v1",
                id=id,
                units=units,
                materials=materials,
                walls={"wall1": wall},
            )
        )
        prepare(result)
        return result

    from tensyl.shells.model import Model

    if not isinstance(model, Model):
        raise TypeError("Capture a prepared assembly or its Fourier model.")
    base = model.base if model.coupled else model
    materials, walls = {}, {}

    def key(section):
        return _tag(record(section, materials), walls, "wall")

    parts = [
        dict(
            name=name,
            surface=_surface(shell.surface),
            wall=key(shell.wall),
            elements=shell.elements,
            cluster=shell.cluster,
            regions={
                b.name: dict(
                    wall=key(b.wall),
                    count=b.count,
                    width=b.width,
                    span=b.span,
                    angle=b.angle,
                    start=b.start,
                    end=b.end,
                    quadrature=b.quadrature,
                )
                for b in shell.regions
            },
        )
        for name, shell in base.assembly.parts.items()
    ]
    if base.is_graph:
        from tensyl.study.stage import capture_stage

        return capture_stage(model, id, units, materials, walls, parts, cases, loads, probes, jobs)
    supports = [
        dict(at=_place(at), edge=asdict(edge))
        for at, edge in [("start", base.start), ("end", base.end), *base.supports.items()]
        if edge is not None
    ]
    harmonics = None
    if model.coupled:
        harmonics = dict(
            orders=list(model.orders),
            angles=model.angles,
            enrichment=model.enrichment,
        )
    actions = dict(loads or {})
    states = {}
    for case in cases:
        if not isinstance(case, ts.Case):
            raise TypeError("Supply an iterable of Case objects.")
        case, forces = model.resolve(case, actions.pop(case.name, ()))
        if case.stage_inputs:
            raise ValueError("Use the stage study format for stage loads.")
        params = {
            k: v for k, v in asdict(case).items() if k != "loads" and k in spec.Case.model_fields
        }
        name = case.name
        if name in states:
            raise ValueError(f"Duplicate case name {name!r}.")
        states[name] = dict(**params, loads=[_action(a) for a in forces])
    if actions:
        raise ValueError(f"Loads refer to unknown cases {tuple(actions)}.")
    if jobs is None:
        jobs = {name: dict(kind="solve", case=name) for name in states}
    result = parse(
        dict(
            format="tensyl.study/v1",
            id=id,
            units=units,
            parts=parts,
            materials=materials,
            walls=walls,
            quadrature=base._mesh.quadrature,
            pressure_offset=base.assembly.pressure_offset,
            harmonics=harmonics,
            supports=supports,
            cases=states,
            probes={name: asdict(p) for name, p in (probes or {}).items()},
            jobs=dict(jobs),
        )
    )
    prepare(result)
    return result
