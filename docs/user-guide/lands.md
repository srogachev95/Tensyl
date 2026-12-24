# Longitudinal lands

A thicker strip between panels can carry more axial force than the surrounding
skin. A weld land can also have much less bending stiffness than the ribs it
replaces. Keep the land section and its angular extent explicit. The ribs in
the acreage retain their usual smeared stiffness.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(70e9, 0.33, density=2700)
skin = ts.prepare(ts.Skin(thickness=0.002, material=metal))
seam = ts.prepare(ts.Skin(thickness=0.004, material=metal, offset=-0.001))
tube = ts.Shell(surface=ts.Cylinder(1.5, 4.0), section=skin, elements=48)
bands = ts.Land(section=seam, count=10, width=0.075)
print(bands.area(tube), bands.mass(tube))
```

The ten lands occupy 3 m². `mass(tube)` counts the complete shell with
that much acreage **replaced** by the land section. Both the mass and
pressure geometry use the common reference radius. The negative
[offset](prepared-wall.md#keep-a-plate-face-flush-at-a-thickness-step)
keeps the outer surfaces flush.

Place the first center at `angle` in radians. The others follow at
\(2\pi/\mathrm{count}\). Choose either a fixed arc `width`, with included
angle \(w/r\) on every ring, or a fixed `span` in radians. The distinction
matters on heads, cones and circular transitions. `bands.aperture(radius)`
returns the included angle. `bands.contains(radius, theta)` broadcasts over
positions and counts both boundary lines as part of the land.

Terminate fixed-width lands before they overlap at small radii. A polar
fitting or a uniform crown belongs on a separate part. The check includes
an interior radius minimum of a concave circular transition.
