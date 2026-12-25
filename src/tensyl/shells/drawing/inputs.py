"""Resolve named cuts, mean pressures and ring Fourier coefficients once."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from dataclasses import replace
from math import cos, sin, tau
from typing import TYPE_CHECKING

from tensyl.shells.drawing.fluids import Pressure
from tensyl.shells.drawing.loads import Case, Joint, RingAction, RingLoad
from tensyl.shells.drawing.topology import Action

if TYPE_CHECKING:
    from tensyl.shells.drawing.assembly import Drawing
    from tensyl.shells.drawing.loads import Edge
    from tensyl.shells.drawing.topology import Layout
    from tensyl.shells.element._mesh import Mesh


def locations(drawing: Drawing) -> dict[str, str | Joint]:
    """Map each unambiguous name to the physical cut or shared circle."""
    if drawing.layout:
        return {name: name for name in drawing.layout.rings}
    names: dict[str, str | Joint] = {"start": "start", "end": "end"}
    for joint in drawing.joints:
        key = f"{joint.left}/{joint.right}"
        if key in names:
            raise ValueError(f"Ambiguous joint name {key!r}. Rename a part.")
        names[key] = joint
    return names


def restraints(
    supports: Mapping[str | Joint, Edge],
    names: Mapping[str, str | Joint],
    start: Edge | None,
    end: Edge | None,
):
    cuts = {"start": start, "end": end}
    joints = {}
    for name, edge in supports.items():
        at = names.get(name, name)
        if isinstance(at, Joint):
            if at in joints:
                raise ValueError(f"Duplicate support at {at}.")
            joints[at] = edge
        elif at in cuts:
            if cuts[at] is not None:
                raise ValueError(f"Duplicate support at {at}.")
            cuts[at] = edge
        else:
            raise TypeError(f"Unknown support {at!r}. Use a Joint or one of {tuple(names)}.")
    return cuts["start"], cuts["end"], joints


def single_cavity(drawing: Drawing) -> str:
    if len(drawing.cavities) != 1:
        raise ValueError(
            "Pressure shorthand requires one cavity. Use named faces and Action loads on a stage."
        )
    return next(iter(drawing.cavities))


def pressure_case(drawing: Drawing, case: Case) -> Case:
    if not (case.pressure or case.pressure_gradient):
        return case
    if case.cavities:
        raise ValueError("Choose pressure or explicit cavity pressures.")
    name = single_cavity(drawing)
    fluid = Pressure(
        pressure=case.pressure + case.ambient_pressure, gradient=case.pressure_gradient
    )
    return replace(case, pressure=0.0, pressure_gradient=0.0, cavities={name: fluid})


def ring_actions(layout: Layout, loads: Iterable[RingAction | Action]) -> Iterator[Action]:
    """Convert a sine and cosine pair to signed total amplitudes at two phases."""
    for load in loads:
        if isinstance(load, Action):
            yield load
            continue
        if (
            not isinstance(load, RingAction)
            or not isinstance(load.at, str)
            or load.at not in layout.rings
        ):
            raise ValueError("Apply an Action at a named ring or cut.")
        radius = layout.rings[load.at].radius
        assert radius is not None
        ring = load._ring(radius)
        scale = tau if ring.pattern is None else 1.0
        for phase, values in ((0.0, ring.cosine), (tau / 4, ring.sine)):
            if phase and not any(values):
                continue
            yield Action(
                load.at,
                *(scale * v for v in values),
                order=ring.order,
                phase=phase,
                pattern=ring.pattern,
                measure=ring.measure,
            )


def shared_actions(
    names: Mapping[str, str | Joint], mesh: Mesh, loads: Iterable[RingAction | Action]
) -> Iterator[RingAction]:
    for load in loads:
        if not isinstance(load, (Action, RingAction)):
            raise TypeError("Use Action, BendingMoment, LateralForce, Torque or RingLoad.")
        at = names.get(load.at, load.at)
        if not isinstance(at, Joint) and at not in ("start", "end"):
            raise ValueError(f"Unknown ring {at!r}. Choose from {tuple(names)}.")
        if not isinstance(load, Action):
            yield load if at == load.at else replace(load, at=at)
            continue
        if load.rotation:
            raise ValueError("A rotational line couple needs explicit ring coordinates.")
        scale = 1.0
        if load.pattern is None:
            index = at._node(mesh) if isinstance(at, Joint) else 0 if at == "start" else -1
            scale = mesh.nodes[index, 1] if load.measure == "per_length" else 1 / tau

        def amplitude(factor: float, load=load):
            return (factor * load.axial, factor * load.radial, factor * load.circumferential)

        yield RingLoad(
            at=at,
            order=load.order,
            pattern=load.pattern,
            measure=load.measure if load.pattern else "total",
            cosine=amplitude(scale * cos(load.phase)),
            sine=amplitude(scale * sin(load.phase)),
        )


def shared_rings(drawing: Drawing) -> dict[str, str | Joint]:
    """Prove that the explicit topology is exactly the ordered chain."""
    graph = drawing.layout
    assert graph is not None
    parts = tuple(drawing.parts)
    expected: dict[frozenset[str], Joint | str] = {
        frozenset((a + ".end", b + ".start")): Joint(a, b)
        for a, b in zip(parts, parts[1:], strict=False)
    }
    for part, side in ((parts[0], "start"), (parts[-1], "end")):
        end = f"{part}.{side}"
        if graph.points[end][1]:
            expected[frozenset((end,))] = side
    names = {}
    for name, ring in graph.rings.items():
        if ring.attachments or any(graph.points[e][1] != ring.radius for e in ring.ends):
            raise ValueError("Shared nodes require direct rigid rings without offsets.")
        location = expected.pop(frozenset(ring.ends), None)
        if location is None:
            raise ValueError("Shared nodes require a single chain in part order.")
        names[name] = location
    if expected:
        raise ValueError("Missing ring in the ordered chain.")
    if graph.faces and (
        len(graph.faces) != 1 or next(iter(graph.faces.values())) != dict.fromkeys(parts, 1)
    ):
        raise ValueError("Shared nodes require a single complete, outward-facing cavity.")
    return names


def shared_pressure(name: str, case: Case) -> Case:
    if set(case.cavities) != {name} or case.pressure or case.pressure_gradient:
        raise ValueError("Choose a single pressure definition for the shared cavity.")
    fluid = case.cavities[name]
    if isinstance(fluid, Pressure):
        if fluid.head is not None or fluid.profile is not None:
            raise ValueError("A pressure profile needs explicit rings.")
        value, gradient = fluid.at(0.0, 0.0), fluid.gradient
    elif isinstance(fluid, (int, float)):
        value, gradient = fluid, 0.0
    else:
        raise ValueError("Liquid fill needs explicit rings.")
    return replace(
        case,
        pressure=value - case.ambient_pressure,
        pressure_gradient=gradient,
        cavities={},
        ambient_pressure=0.0,
    )
