# Locate a section on a shell

Use the same fraction `u` for the drawing and the result. Zero is the start of
the part and one is the end. A cylinder of length 10 m therefore has its
midspan at 5 m.

```python
import tensyl as ts

barrel = ts.Cylinder(radius=2.0, length=10.0)
midspan = ts.meridian(barrel, 0.5)
assert midspan.x == 5.0
```

For a straight generator the fraction measures axial distance divided by
length. For a head or arc it measures the fraction of the generating angle.
Use `assembly.at(part, u=...)` for the axial coordinate on the assembled
drawing. The [meridian API](../api/geometry.md) gives the signed curvatures
and the derivatives of each profile.

[![Cylinder local directions](../assets/diagrams/cylinder-axes.svg)](../assets/diagrams/cylinder-axes.svg "Open full-size diagram")

The first axis follows the meridian. The second points toward decreasing
azimuth so that their cross product points outward. On this cylinder the
meridional curvature is zero and the hoop curvature is −0.5 per metre.
Use [the tank example](../getting-started/first-tank.md) to attach a prepared
wall to a profile. Draw another part where the wall changes along the axis.

## Moving from 0.4.0

Replace `cylinder.point_at(x, theta)` with `meridian(cylinder, x / cylinder.length)`
for the profile and pass `theta` in radians to the solution query.
A spherical cap begins at its pole. Recheck stations against the physical
drawing before transferring old polar coordinates. The live field, cache,
atlas interpolation, flat plate chart and triaxial ellipsoid chart have been
retired. [Saved grids](../api/file-format.md) retain their original coordinates.
