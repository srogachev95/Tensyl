# Draw a wall

Start with a cut through the hardware. Mark the surface where you want
to report moments. List each layer from the inside face to the outside.
In the [tank example](../getting-started/first-tank.md), the ribs lie
inside the barrel and the skin midplane is the reference surface.

```python
import tensyl as ts
from math import pi

al = ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23e-6)
skin = ts.Sheet(0.002, al)
web = ts.Grid(0.025, al,
              ts.Rib(0.002, 0.100, name="stringer"),
              ts.Rib(0.002, 0.150, name="ring", angle=pi/2))
wall = ts.Wall(web, skin)
print(wall.faces, wall.A, wall.B, wall.D, wall.areal_mass)
```

Here the faces lie at −26, −1 and +1 mm. A stringer runs along axis 1
and repeats every 100 mm in direction 2. The ring runs along axis 2.
Measure pitch normal to the rib and angles in radians from 1 toward 2.
The grid's shared height is the clear depth of its ribs.

## Keep a plate face flush at a thickness step

Set `datum="outer"` to hold the outside face fixed while changing
thickness. Positive `offset` moves the entire stack outward. The default
`"skin"` bisects all the sheets together, which requires them to touch.
Use `"inner"`, `"middle"` or `"outer"` for separated faces or a bare
grid. The datum matters because it sets the moment arm of every stress.

## Machine a grid

```python
--8<-- "docs/examples/scripts/panel_workflows.py:setup"
```

The shortcut subtracts the skin from the stock height. Its result is
an ordinary wall. For an equilateral grid, use `ts.isogrid` with
`width` and `side_length` in place of the two families. Side length
runs between nodes. For any other straight pattern, add a `Rib` per
direction. Ribs must pass straight through intersections. The
[wall theory](../theory/wall.md) explains why a hexagon behaves differently.

## Draw a tee or a hat

Draw an inward tee as a flange, then the web, then the skin.

```python
flange = ts.Grid(0.002, al, ts.Rib(0.014, 0.1, name="cap"), name="flange")
blade = ts.Grid(0.020, al, ts.Rib(0.002, 0.1, name="stem"))
tee = ts.Wall(flange, blade, skin)
```

Each strip contributes its own axial and bending energy. A hat with
two vertical webs has two ribs in the web layer. For a closed section,
supply the total torsional rigidity as `GJ` on one rib per repeat
and set `GJ=0` on the others. Verify the assumed shear path and the
connection to the skin. A web and flange have separate stress readings.

## Use a laminate

```python
--8<-- "docs/examples/scripts/materials_sections.py:laminate"
```

Layup notation uses degrees. The first entry is innermost, ± adds a
pair, and the final s mirrors the stack. An individual `Sheet` takes
radians. A symmetric laminate has zero coupling about its midpoint.
The [plate references](../references.md#plates-shells-and-laminates)
give the plane-stress transformations.

### Approximate a laminated blade

If the sides of a balanced, symmetric laminate can contract freely,
apply a unit longitudinal force per width. Its extension is
$[A^{-1}]_{11}$, so $E_{\rm axial}=1/(t[A^{-1}]_{11})$.

```python
--8<-- "docs/examples/scripts/materials_sections.py:blade"
```

This example matches the blade's axial stiffness and mass. It sets
torsion to zero and uses a nominal Poisson ratio. Establish the actual
torsion and shear separately before using those quantities. The
equivalent rib has no ply stress recovery or thermal expansion data.

## Use measured stiffness

Pass `ts.Section(abd)` for a symmetric six by six matrix in the
[wall convention](../theory/conventions.md). Supply `areal_mass`,
`thermal`, `shear`, `pitch` and `height` where known. This supports
shell analysis without inventing layers. A stress probe requires
the physical drawing.

Continue with [loads and stresses](homogenization.md) or
[choose a sandwich core](cores.md).
