# How much load does each rib carry?

A line load of 100 kN/m acts at the skin midplane of an aluminum
orthogrid. The ribs sit on the inward face. If a fixture holds the wall
flat, each stringer carries about 1,975 N in compression. If the same
wall can bend freely, the stringer carries only 534 N. The applied
force, drawing and material are identical.

Run [the complete example](../examples/scripts/prepared_wall.py) from the
repository with `uv run python docs/examples/scripts/prepared_wall.py`.

```python
--8<-- "docs/examples/scripts/prepared_wall.py"
```

The example uses m, N, Pa and kg. The 27 mm overall height includes the
2 mm skin. A stringer runs along axis 1, with 100 mm between stringers
along axis 2. Rings repeat every 150 mm along axis 1. Each web projects
25 mm from the inward skin face. Its centroid lies at −13.5 mm from
the skin midplane. See [axes and signs](../theory/conventions.md).

## Stop at the stiffness if that is all you need

`ts.prepare(wall)` returns the section used in both calculations. Inspect
`section.A`, `section.B`, `section.D`, `section.abd` and `section.As` for
the individual blocks, the assembled six by six tangent and the transverse
shear block. `section.areal_mass` is 7.632 kg/m². To check it, subtract the
volume milled from each opening from the original 27 mm plate. Subtracting
one rectangle leaves the common rib volume only once.

The default [analytical model](../theory/tangent-plane-homogenization.md)
sums the strain energies of the skin and two continuous blades. Each
member passes through the crossing. Blade torsion uses the open-strip
approximation and the blade shear corrections are omitted. The skin
supplies the transverse shear block. For a general beam cell the mass
also follows its additive member definition. Use the physical orthogrid
drawing for the mass of an integral crossing. Unknown density gives `None`.

For the stress distribution in a bay or an individual web, use the
[periodic plate model](periodic.md) with the same drawing.

You can also prepare a `Skin`, any [cell pattern](rib-patterns.md), or an
`ABDStiffness` in the engineering shear convention. Use `section.capabilities`
to see which responses the supplied information supports. The drawing or
cell remains available, even when two different patterns give the same
matrix. Use `context=ts.ValidityContext(...)` to supply curvature and
response length scales. Review `section.validity.warnings` and
`section.assumptions` before choosing a model.

## Specify what restrains the panel

Let each triple be ordered 11, 22, 12, with engineering shear strain and
twist. Compression is negative. At fixed curvature solve
`A ε = N + N_T ΔT − B κ` and calculate the required moment. For an
applied moment solve the complete coupled system with both thermal
resultants added to the mechanical loads. For the flat panel above the
required moment about the reference has first component +266.63 N·m/m.
The freely bending panel takes a curvature of −0.03858 per meter in
direction 1. Use `section.evaluate(strain=..., curvature=...)` when both
kinematic quantities are already known.

A temperature increment uses the material's `alpha`. For a supplied
stiffness or generic cell provide the entire section's `thermal` resultants
per unit change, about the same datum. Every member also needs its own
thermal expansion for recovery. Unknown expansion cannot stand in for
zero.

## Evaluate multiple cases together

```python
loads = [[-100_000, 0, 0], [-80_000, 10_000, 5_000]]
states = section.solve(membrane_force=loads, moment=[0, 0, 0])
members = states.recover()
print(members.labels)
print(members.axial_force[:, 0])  # stringer in both cases
```

Leading axes broadcast across force, moment or curvature and temperature.
All states share the same matrix solve. Member forces and centroid moments
are per physical member in original cell order. The analytical model uses
the affine strain, with zero transverse shear strain. A recovered skin
stress is the in-plane plane-stress response at the indicated face.
Pressure bending within a bay, joint stresses and local instability
require additional analysis.
