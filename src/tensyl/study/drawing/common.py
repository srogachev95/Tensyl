"""Side-by-side equilibrium checks for intact v2 drawings.

Translate one independent case to the common explicit rings. Keep the
v2 reader, resolved stations and section construction. A comparison may
supply fixed orders and a fit. It never chooses the reporting path.
"""

import numpy as np

import tensyl as ts
from tensyl.io._wall import DrawingInput

from .junctions import matrix

TAU = 2 * np.pi


def _wall(model, name, part):
    spec = model.study.walls[name]
    surface = model.study.parts[part].surface
    if isinstance(spec, DrawingInput):
        radius = surface.radius if surface.kind == "cylinder" else None
        sizes = tuple(spec.dimensions(radius))
        if any(isinstance(d, list) for d in sizes):
            raise ValueError(f"Use a constant section for the comparison on {part}.")
    else:
        sizes = ()
    return model.sections.build(name, sizes, model.study.reference_temperature)[0]


def _part(model, name, part):
    regions = []
    for label, band in part.bands.items():
        pattern = ts.Pattern(span=band.span, count=band.count, angle=band.angle)
        regions.append(
            pattern.region(
                label,
                _wall(model, band.wall, name),
                start=model.position(name, band.start),
                end=model.position(name, band.end),
            )
        )
    return ts.Shell(
        surface=model.profiles[name].surface,
        wall=_wall(model, part.wall, name),
        elements=part.elements,
        regions=tuple(regions),
    )


def _ring(ring):
    attachments = {}
    for side, labels in ring.attachments.items():
        (law,) = labels.values()
        if law.kind == "elastic":
            attachments[side] = ts.Attachment(matrix=matrix(law))
    return ts.Ring(*ring.sides, radius=ring.radius, attachments=attachments)


def _action(model, name, scale):
    if name not in model.study.actions:
        raise ValueError("Compare ring loads and cavity pressure separately from surface loads.")
    action = model.study.actions[name]
    held = model.study.supports.get(action.at, "free")
    if held == "clamped" or (held == "fixed" and any(action.components[:3])):
        raise ValueError("Apply loads to a free coordinate.")
    arc = action.span * action.count
    pattern = None
    if arc < TAU:
        pattern = ts.Pattern(span=action.span, count=action.count, angle=action.angle)
    if action.measure == "per_length":
        scale *= arc * model.radius[action.at]
    elif action.measure == "per_radian":
        scale *= arc
    components = np.asarray(action.components) * scale
    return ts.Action(
        action.at, *components, order=action.order, phase=action.phase, pattern=pattern
    )


def solve(model, name, *, orders=None, enrichment=None):
    """Compare one case at the reference temperature. Return the common Solution."""
    source = model.study
    if model.identity != source.model_dump_json():
        raise ValueError("Prepare the modified drawing again.")
    case = source.cases[name]
    if case.parent or case.temperature or case.stability or case.buckling or case.steps != 1:
        raise ValueError("Compare one independent, unheated equilibrium without a history.")
    if enrichment is not None and orders is None:
        raise ValueError("Give fixed orders for an explicit fit.")
    assembly = ts.Assembly(
        {k: _part(model, k, p) for k, p in source.parts.items()},
        rings={k: _ring(r) for k, r in source.rings.items()},
        cavities={k: ts.Cavity(*sides) for k, sides in source.cavities.items()},
    )
    assert assembly.layout is not None
    supports = {cut: ts.Edge() for cut in assembly.layout.cuts}
    restraints = {
        "free": ts.Edge(),
        "fixed": ts.Edge(axial=True, radial=True, circumferential=True),
        "clamped": ts.Edge.clamped(),
    }
    supports.update({k: restraints[v] for k, v in source.supports.items()})
    base = assembly.prepare(supports=supports, quadrature=source.quadrature)
    actions = tuple(_action(model, k, v) for k, v in case.actions.items())
    if orders is not None:
        base = base.fourier(orders, enrichment=enrichment, loads=actions)
    load = ts.Case(name=name, cavities={k: case.pressures.get(k, 0.0) for k in source.cavities})
    return base.solve(load, loads=actions, geometry=case.geometry, tolerance=source.tolerance)
