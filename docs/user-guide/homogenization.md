# Load a wall and read stresses

<span id="homogenization-and-results"></span>
## Reading the result

A free panel bends under a tensile load if the ribs sit to one side
of the reference surface. Restrain the panel flat and it develops a
reaction moment instead. Try both calculations on this outward grid.

```python
--8<-- "docs/examples/scripts/panel_workflows.py:setup"
free = stiffness.solve(membrane_force=[10000, 0, 0], moment=[0, 0, 0])
flat = stiffness.solve(membrane_force=[10000, 0, 0], curvature=[0, 0, 0])
print(free.curvature, flat.moment)
```

## Reading the blocks

Membrane forces and moments use the same component order as
strain and curvature, 11, 22 and engineering 12. Tension is positive.
Use `evaluate(strain=..., curvature=...)` to start from deformation.
The [integrals through the thickness](../theory/wall.md) give the
relation between deformation and load.

<span id="stiffener-families"></span>
## Strains and member loads

```python
print(free.sheet_stress(axes="material"))
print(free.rib_stress(), free.rib_forces().axial)
np.testing.assert_allclose(free.load_split().sum(axis=-2),
                           [10000, 0, 0, 0, 0, 0], atol=1e-10)
```

Sheet stresses end in sheet, face and component. Rib stresses end
in rib and face. Face zero is inward, face one outward. The default
sheet axes follow the wall. Use material axes for ply allowables.
`rib_forces()` gives axial force, centroidal bending moment and torque
for one rib. `load_split()` returns force and moment per unit panel
width at the specified datum, including twist.

## Panel mass

For a sheet, multiply thickness by density. For a grid, multiply by
the fraction occupied by metal, $1-\prod_i(1-w_i/p_i)$. This counts
crossings once. It estimates overlap for three or more directions.
Omit density on one constituent and the mass is unknown.

## Thermal loading of a stiffened cell

```python
--8<-- "docs/examples/scripts/materials_sections.py:thermal"
```

The free sheet extends 0.00115 in each direction. To restrain it,
evaluate zero strain and curvature at the same temperature change.
The force is compressive. Supply expansion for every load-bearing
material, including a stated zero where appropriate.

## Comparing ABD stiffnesses

Use a common datum, axis orientation and units. Compare each block
against its own scale. For a symmetric laminate, a small absolute
residual in B can come from cancellation.

## Diagnostics

An isolated rib family cannot carry an arbitrary membrane force.
A singular solve needs a physically supported wall or prescribed
strains. A [sweep](design-sweeps.md) keeps invalid rows in place.
Check their diagnostics before comparing designs.
