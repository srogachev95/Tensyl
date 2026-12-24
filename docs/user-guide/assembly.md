# Assemble a vessel

The two heads and the barrel below meet at the skin midplane.
Specify the part order once, from the low end of the x axis to the high
end. Tensyl places each part at the end of its neighbor.

```python
import tensyl as ts

aluminum = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700)
section = ts.prepare(ts.Skin(thickness=0.002, material=aluminum))
aft = ts.EllipsoidalHead(radius=1.5, depth=0.75, end="start")
forward = ts.EllipsoidalHead(radius=1.5, depth=0.75, end="end")
tank = ts.Assembly({
    "aft": ts.Shell(surface=aft, section=section, elements=40),
    "barrel": ts.Shell(surface=ts.Cylinder(radius=1.5, length=4), section=section),
    "forward": ts.Shell(surface=forward, section=section, elements=40),
})
print(tank.length, tank.volume, tank.mass)
print(tank.at("barrel", u=[0, 0.5, 1]).x)
```

The barrel starts at 0.75 m and ends at 4.75 m. The two heads together
sweep out one ellipsoid, so the full tank volume is 11.25π m³. This is
the volume inside the reference surface. For an open chain the same
integral ends at two imaginary flat disks. Those disks add no shell
area or mass. `closed` means that both ends reach smooth poles.

## Choose the reference before assigning loads

Each radius locates the prepared section datum. For an integral orthogrid
this is the skin midplane. For a supplied matrix, locate the surface at
the datum used to calculate its B block. Direction 1 points along the
meridian toward increasing x. Direction 2 points against increasing
azimuth, so the right-handed normal points outward. A positive radius
change expands a cylinder. At a pole the normal is axial.

Use `u` from zero to one on each part. A straight part uses axial distance
divided by length. An ellipse or circle uses the fraction of the generating
angle. `ts.meridian(surface, u)` returns the same geometry before axial
placement. The meridional and hoop curvatures are negative on a convex
sphere. At the pole the limiting hoop curvature equals the meridional one.
Compare `tank.at("aft", u=1).curvature` with
`tank.at("barrel", u=0).curvature`. The radius and tangent agree across
the joint although the meridional curvature changes.

Specify `cut_radius` to stop an ellipsoidal head at an opening. Its
`depth` remains the pole-to-equator dimension before cutting. Circular
arcs use the tangent angle from the positive axis toward increasing
radius, in radians. A circular ogive attached to a barrel starts at angle
zero and turns toward negative angles. Stop before a sharp tip.

## Connect an interior ring

`tank.joints` lists the adjacent part pairs. For example,
`tank.prepare(supports={ts.Joint("aft", "barrel"): ts.Edge.clamped()})`
holds the translations and rotation at the first joint. Leave the mapping
empty for a continuous shell without interior attachments. The
[load transfer example](coupled.md#apply-a-load-between-the-ends) shows
how to apply a load to another ring and read the reactions.

## Geometry checks

A smooth joint needs equal radii and tangent directions. Tensyl rejects
corners, steps in the reference radius and connections through a pole.
Different section properties on the two sides are allowed. A rigid
joint shares translations and the tangent plane. The two sections can
develop different axial strain and shear. Read both sides at the joint,
for example `solution.at("aft", u=1)` and `solution.at("barrel", u=0)`.
See the [joint equations](../theory/shell-energy.md#tangent-plane-at-a-change-of-section)
and the check on the angle between the two deformed normals.

For the generating curve (x, r), use the surface of revolution integrals
`dA = 2π r ds` and `dV = π r² dx`. Area, volume and arc length use
48-point Gauss integration independently of the structural mesh. The mass
is the area times each section's flat areal mass. Missing density on any
part leaves the assembly mass unknown. Offset-volume corrections for
thick ribs and detailed joint masses belong in a more resolved mass model.
The geometry tests check the sphere, cap, frustum and an oblate vessel
against closed forms. Extreme aspect ratios merit a separate integration
check.
