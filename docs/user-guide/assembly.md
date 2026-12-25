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

## Resolve a short boundary layer

By default a shell divides its parameter \(u\) into equal intervals.
To concentrate elements near a cut or a change of stiffness, set
`cluster="start"`, `"end"` or `"both"` when creating a `Shell`.
`shell.stations` gives the actual boundaries in the same coordinate.
The choice changes only the mesh. A probe at a given \(u\) stays at
the same physical location.

```python
coarse = tank.prepare()
graded = coarse.remesh(
    elements={"barrel": 64},
    cluster={"aft": "end", "barrel": "both", "forward": "start"},
)
fine = graded.refine(2)
```

The grid starts at \(s=i/N\). At the start use \(u=s^2\), and at
the end reflect this map. To cluster at both ends use
\(u=\sin^2(\pi s/2)\). In the clustered region the distance to an
end in parameter space has a floor of 1/32 of the corresponding uniform
distance. This numerical choice limits the growth in bending stiffness
with decreasing element length. It also preserves existing nodes under
integer refinement. Excessive grading can still create conditioning
problems. Compare forces, stresses and wavelengths in the coarser
interior as well as at the joint. See the
[derivative refinement study](sensitivity.md#clustering-at-the-joint).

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

## Locate the pressure surface

For a shell with a continuous liner 1.5 mm inside the structural datum,
set a negative `pressure_offset` on the assembly.

```python
lined = ts.Assembly(tank.parts, pressure_offset=-0.0015)
print(lined.volume, lined.pressure_volume)
fill = lined.prepare().solve(ts.Case(name="fill", pressure=80_000))
print(fill.volume_change(), lined.pressure_volume + fill.volume_change())
```

Use the same top-level field in a [study](studies.md). The default is zero.
`volume` refers to the datum. `pressure_volume` is the initial volume
inside the pressure face. A sealed solution returns the signed change
on that face. With linear geometry this is the first variation only.
A change to `Skin.offset` alone moves the material. It leaves the pressure
face where you put it. Likewise a sweep of gauges holds the fluid boundary
fixed. Specify the new distance explicitly if the fluid boundary moves
with a gauge.

The [parallel surface](../theory/shell-energy.md#parallel-pressure-face)
must stay regular and free of intersections. Tensyl checks the two
initial parallel stretches. The analyst must also check the deformed
shape and clearance to other surfaces. One constant offset represents
one continuous pressure face across all parts and lands. It cannot
follow a step in liner height, a rib flank or a corrugation in the stock.

At a cut, a nonzero offset needs an axial tangent and `radial`,
`circumferential` and `rotation` restraints. This keeps the parallel
rim on the same end plane. The rim can translate axially. Use
`caps=True` to apply pressure on a sealed cut. The thrust already uses
the pressure radius. The offset does not change the section reference,
areal mass, cap stiffness or the moment arm of an applied ring action.

## Use named rings for restraints and actions

Every drawing prepares a `ts.Model`. Every equilibrium returns a
`ts.Solution`. The ordered tank above has two shared circles,
`aft/barrel` and `barrel/forward`. An open chain also accepts `start`
and `end` for its cuts. At a pole, omit the restraint. Use
`model.ring_names` to inspect the mapping.

```python
model = tank.prepare(supports={"aft/barrel": ts.Edge.clamped()})
load = ts.Action("barrel/forward", axial=1_000)
case = ts.Case("service", pressure=30_000, loads=(load,))
state = model.fourier(orders=(0, 1)).solve(case)
print(state.at("barrel", u=0.5).membrane_force)
```

An unpatterned `Action` specifies the total amplitude over a full circle.
For order (n) and phase (phi) its density per radian is
(F\cos(n\theta-\phi)/(2\pi)). The cosine and sine entries on
`RingLoad` already specify force per radian. Patterned loads use either
the total over the arcs or the intensity per unit length. Supply loads
on the case or as the separate `loads` argument once. The returned
state stores the resolved actions in `state.loads`. An unbalanced axial
ring action needs an axial support.

The same case and field queries work with [explicit rings](stage.md).
For one cavity, `pressure` is the signed difference from ambient.
With several cavities, specify each pressure by name. Use
`state.buckling(increment, orders=...)` to hold the state's case and
actions fixed while scaling the increment. This recomputes the preload
on the selected path. On an explicit drawing a uniform pressure increment
requires a single cavity with outward-facing parts. The result gives the
signed critical pressure or tested bound in pressure units. A chain reports
a load factor. Use `model.capability` for a general hardware test.

For a drawing with named rings, `prepare(shared_nodes=True)` requests the
banded chain calculation. The parts must form a single tangent chain in
mapping order, with direct rigid attachments, coincident radii, and at most
one complete cavity. The compiler checks these conditions and retains
aliases for the original ring names. Keep the default explicit coordinates
for individual branch actions, offsets, slip, finite supports, liquid fill,
or extraction. Shared nodes cannot report separate branch actions.
