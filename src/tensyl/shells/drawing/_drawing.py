"""Continuous drawing variables shared by chains and branched assemblies."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from typing import TYPE_CHECKING

from tensyl.shells.drawing.topology import DIRECTIONS, Attachment, Ring

if TYPE_CHECKING:
    from tensyl.shells.drawing.lands import Land
    from tensyl.shells.model import Model
    from tensyl.walls.section import PreparedSection


def _laws(model: Model):
    if model.assembly.rings is not None:
        for ring, joint in model.assembly.rings.items():
            for end, law in joint.attachments.items():
                yield f"attachments.{ring}.{end}", law
        for name, edge in model.supports.items():
            if isinstance(edge, Attachment):
                yield f"supports.{name}", edge


def dimensions(model: Model) -> dict[str, float]:
    header: dict[str, PreparedSection | Land] = {
        name: p.section for name, p in model.assembly.parts.items()
    }
    for (name, label), band in model.assembly.region_map.items():
        key = f"{name}.{label}"
        if key in header:
            raise ValueError(f"Ambiguous drawing dimension prefix {key}.")
        header[key] = band
    result = {f"{prefix}.{k}": v for prefix, s in header.items() for k, v in s.dimensions.items()}
    for prefix, law in _laws(model):
        if prefix in header:
            raise ValueError(f"Ambiguous drawing dimension prefix {prefix}.")
        for key in DIRECTIONS:
            value = getattr(law, key)
            if not isinstance(value, str) and value > 0:
                result[f"{prefix}.{key}"] = value
        if law.pattern is not None:
            for key in ("width", "span", "angle"):
                value = getattr(law.pattern, key)
                if value is not None:
                    result[f"{prefix}.{key}"] = value
    return result


def resize(model: Model, changes: Mapping[str, float]) -> Model:
    if not isinstance(changes, Mapping) or not changes:
        raise ValueError("Supply a nonempty mapping from dimension names to scalar values.")
    known = dimensions(model)
    updates = {}
    for name, value in changes.items():
        if name not in known:
            raise ValueError(f"Unknown dimension {name!r}. Choose from {tuple(known)}.")
        prefix, _, key = name.rpartition(".")
        updates.setdefault(prefix, {})[key] = value
    sections = {
        name: shell.section.resize(**updates[name])
        for name, shell in model.assembly.parts.items()
        if name in updates
    }
    regions = {}
    for (name, label), _ in model.assembly.region_map.items():
        if f"{name}.{label}" in updates and name not in regions:
            regions[name] = tuple(
                b.resize(**updates[k]) if (k := f"{name}.{b.name}") in updates else b
                for b in model.assembly.parts[name].regions
            )
    if model.assembly.layout is None:
        other = model.with_sections(sections) if sections else model
        return other.with_regions(regions) if regions else other
    if model.restraint is not None:
        raise ValueError("Extract from the resized installed stage.")
    laws = {}
    for prefix, law in _laws(model):
        if prefix in updates:
            args = updates[prefix]
            patch = {k: args.pop(k) for k in ("angle", "span", "width") if k in args}
            pattern = replace(law.pattern, **patch) if patch else law.pattern
            laws[prefix] = replace(law, pattern=pattern, **args)
    if not laws and not regions:
        return model.with_sections(sections)
    parts = {
        k: replace(p, section=sections.get(k, p.section), regions=regions.get(k, p.regions))
        for k, p in model.assembly.parts.items()
    }
    assert model.assembly.rings is not None
    rings = {
        name: Ring(
            *r.ends,
            radius=r.radius,
            attachments={
                k: laws.get(f"attachments.{name}.{k}", v) for k, v in r.attachments.items()
            },
        )
        for name, r in model.assembly.rings.items()
    }
    supports = {k: laws.get(f"supports.{k}", v) for k, v in model.supports.items()}
    assembly = replace(model.assembly, parts=parts, rings=rings)
    return type(model)(
        assembly,
        supports,
        model.quadrature,
        model.orders,
        enrichment=model.enrichment,
        loads=model.pattern_loads,
    )


def mass_gradient(model: Model) -> dict[str, float]:
    """Differentiate only physical reference areas and densities at fixed radii."""
    if model.assembly.mass is None:
        raise ValueError("Assembly mass requires density on every section and land.")
    result = dict.fromkeys(dimensions(model), 0.0)
    for name, shell in model.assembly.parts.items():
        remaining = shell.area
        for band in shell.regions:
            area = band.area(shell)
            remaining -= area
            prefix = f"{name}.{band.name}"
            key = "width" if band.width is not None else "span"
            assert band.section.areal_mass is not None and shell.section.areal_mass is not None
            contrast = band.section.areal_mass - shell.section.areal_mass
            result[f"{prefix}.{key}"] = area * contrast / band.dimensions[key]
            if band.section.dimensions:
                for k, d in band.section.derivatives().items():
                    assert d.areal_mass is not None
                    result[f"{prefix}.{k}"] = area * d.areal_mass
        if shell.section.dimensions:
            for k, d in shell.section.derivatives().items():
                assert d.areal_mass is not None
                result[f"{name}.{k}"] = remaining * d.areal_mass
    return result
