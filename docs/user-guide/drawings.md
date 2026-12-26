# Interrupted joints and thermal histories

Take a cylinder with four openings that reach the upper rim. First ask how
the remaining weld carries thrust. Leave the cylinder intact and interrupt
the connection. Next remove the material below each gap. Now both the load
path and the available heat path have changed. These two drawings give you
a way to separate the effect of the weld from the effect of the opening.

The experimental `tensyl.study/v2` format uses SI, radians and absolute
kelvin unless the temperature input specifies a conversion. It uses the
existing equivalent sections and shell strain measures on a full-circle
mesh with local angular interpolation. Keep using [v1](studies.md) for the
Fourier, fixed-level fluid, design sweep, sensitivity and arc-length
continuation workflows. Loading a v1 file preserves its original units and
force conventions.

## Run a common-dome example

Install the solver extra. The input contains the entire drawing. No service
or external material database is needed.

```bash
uv run --extra solver tensyl example interstage > stage.yaml
uv run --extra solver tensyl validate stage.yaml
uv run --extra solver tensyl run stage.yaml --job both --html history.html
uv run --extra solver tensyl schema --version v2
```

The two cavities share one shell called `common`. The aft tank uses the
opposite side of that shell from the forward tank. To inspect the signed
pressure and peak stress at each accepted state, run the following in
Python.

```python
from tensyl import study

drawing = study.parse(study.example("interstage"))
model = study.prepare(drawing)
result = model.solve("both")
for step in result.report["history"]:
    print(step["case"], step["signed_pressure"]["common"], step["strength"]["peak"])
```

The net pressure on the common dome returns to zero when both tank pressures
reach 300 kPa. The intermediate differential can govern. Compare `both` with
`simultaneous`, which starts at the same cold equilibrium and raises both
pressures together. In an elastic problem with a unique stable equilibrium
the final states can agree. Even then, peak stress on the way there may differ.
Near a bifurcation or a turn the same applied loads can also admit different
equilibria. These histories describe quasi-static elastic equilibria. There
is no plastic memory, contact, transient heat flow or dynamic collapse model.

### Edit the arcs

In `rings.mount`, the first side supplies an intact reference circle. By
default each other side follows it continuously. The following fragment
overrides that default for the skirt only. It leaves four gaps centered at
0°, 90°, 180° and 270°. The total connected angle is 320°.

```yaml
mount:
  sides: [lower.start, bottom.end, skirt.end]
  attachments:
    skirt.end:
      weld: {kind: tied, count: 4, angle: 0.7853981633974483, span: 1.3962634015954636}
```

Use several names to mix tied, free and elastic intervals. For example,
replace the `weld` entry with the following two entries. All unlisted
intervals on this branch are free. The angular center can cross the seam.

```yaml
left: {kind: tied, angle: 1.2, span: 0.8}
right: {kind: elastic, angle: 3.7, span: 1.1, stiffness: [1e9, 2e9, 1e9, 2e6]}
```

In the transported frame, slip \(d\) has components along the axial, radial
and positive hoop axes followed by spin about the hoop. Give diagonal terms
or a symmetric positive semidefinite four by four matrix. Translation
stiffness is N/m² and rotation stiffness is N per radian. With reference
ring radius \(R\), each elastic arc contributes

\[
 U_j=\frac12\int_{\theta_a}^{\theta_b}d^T K d\,R\,d\theta .
\]

The ring radius defaults to the largest attached radius. A difference in
radii gives a rigid arm in the rotating frame. Use `smooth: true` to require
matching radii and tangents. Omit it for a corner or a branch. Tied nodes
share translation, angular derivative, spin and spin derivative. Each branch
keeps its own stretch and in-plane shear. Coincident tied translation is
continuous throughout the angular interval. Spin and offset compatibility
are imposed at the nodes. Refine the interval to check physical rotation
between nodes. The open lips can move in either direction, including through
one another.

Read `report["connections"]["skirt.end"]`. The arc forces act on the ring
and the moments use the undeformed arm about its center, in Cartesian
coordinates. At adjacent arc names a shared nodal action is split equally.
The samples give the displacement difference from the first side, the
spring slip and the physical law traction. A sample belongs to the interval
starting at that angle. Direct gap traction is zero. A tie has no spring
traction reading. Use integrated reactions near an endpoint. A corner
value there can depend strongly on the mesh.

### Remove material

Add this fragment to `parts.skirt` to remove the last fifth of the skirt
over those same gaps. Changing `end` to 0.95 leaves a continuous rim.

```yaml
openings:
  slots: {kind: window, start: 0.8, end: 1, count: 4, span: 0.17453292519943295}
```

A `rounded` window adds a corner `radius` in metres. For a circular port use
`{kind: circle, center: 0.5, angle: 0, radius: 0.08, divisions: 32}`.
A `curve` takes a center, an angle and a closed sequence of 3n+1 cubic
Bézier control points. The first coordinate is signed meridian distance
from the center. The second is signed arc length on the center circle in
the positive azimuth direction. Divide it by that circle's radius to get
the angular offset. This fixes the drawing convention on a taper.

Straight sides are fitted to element lines. Curved outlines are polygonal
approximations. Inspect the resolved \((u,\theta)\) loops in `outlines`.
Increase `divisions` separately from the shell mesh. Integration is split
where a loop crosses an element line. Cells with no material have no
unknowns. A partially cut cell retains the original interpolation. A thin
ligament, a nearly empty cell or two separate pieces of material in one
cell can give poor conditioning or spurious coupling. Use enough element
lines to separate the lips and verify the response against refinement.
Curved openings remain experimental. The model gives nominal equivalent
shell stresses away from corners. Rib terminations, exposed core, local
skin buckling, weld stresses and stress concentration factors require
separate treatment.

An opening invalidates a closed pressure cavity on its host. For a known
load on the remaining material, define a `surface_loads` entry with
`part`, `kind: normal_pressure` and a `value` in Pa. This is a dead load
along the original outward normal. A closed cavity instead uses pressure
times the change of enclosed volume. A surface load of kind
`axial_acceleration` applies minus the local wall mass per area times
acceleration in m/s² along the common axis. Give the load name and factor
in the case's `actions`.

## Reuse a drawing on a different profile

Use the [same wall layers](studies.md#carry-a-custom-grid-into-a-study)
as in a section study. In a stage drawing, any layer thickness, rib
height, width, pitch, torsion constant `GJ` or wall offset can be a table
of `[u, value]` pairs. Cover the part with increasing stations. Tensyl
interpolates linearly. A meridional rib count uses the local radius at
each station. For heat flow along the surface each sheet contributes
its thickness times its rotated conductivity and each rib contributes
only along its length, weighted by width over pitch. A shear core
contributes no in-plane conductance in this model.


```python
from tensyl import study

d = study.parse(study.example("taper"))
d.parts["barrel"].surface.length = 2.4
restored = study.parse(d.model_dump_json(), syntax="json")
assert study.parse(d.yaml()) == restored
m = restored.prepare()
print(m.validate()["stations"]["barrel"]["mount"]["distance"])
```

The mount moves from 1.8 to 2.2 m along the barrel. The two edges of its
100 mm band move to 2.15 and 2.25 m. A reference such as `barrel.mount`
specifies both the part and its station. A station can use local axial
`x`, meridian `distance`, `fraction` of meridian length or the generating
parameter `u`. Supply `relative_to` for a signed offset from another station.
The numbers in band and opening limits are normalized \(u\) coordinates.
Only a named load, support or connection introduces ring kinematics.
Defining a probe by itself imposes no restraint.

The cylinder, cone, circular arc, ellipsoid head, sphere and cap share
one axis. A custom `kind: cubic` profile has 3n+1 Bézier `points` in
\((x,r)\), beginning at \(x=0\). Match derivative vectors at the internal
knots. Each piece gets equal parameter length. The radius must remain
positive except at a smooth end pole. The profile must advance axially.
Tensyl checks radius extrema inside each piece. Check global clearances
between branches yourself.

Use a full replacement `band` for a step in construction. For a gradual
change, give a dimension as ascending pairs of \([u,\text{value}]\).
The grid on the taper uses 48 stringers and recomputes the pitch as
\(2\pi r/48\). Use `stringer_pitch` in `dimensions` instead of
`stringer_count` for a constant physical pitch. The section checks
pitch and height against local curvature. Check the pitch against
the governing wavelength separately.

Ring action `components` follow the same four directions as slip.
Choose `total` over the supplied arcs, `per_length` on the reference
ring or `per_radian`. Harmonic intensities multiply
\(\cos(n\theta-\text{phase})\). Use an intensity for positive order.
A positive axial force points in increasing x. The `taper` example
passes compressive thrust through a stiffened frustum tangent to a
truncated head. The separate lid closes the pressure boundary.

## Map temperature and fill missing regions

Every material point in a local section sees one temperature. A boundary
names its part, stations and angular support. Use a constant or pairs
\([u,T]\), or supply `xyzt` rows in metres and temperature on the undeformed
reference surface. Use `frame: assembly` or `part` for the x origin.
The axial coordinate locates the station, and the radial mismatch must
lie within the stated tolerance. An XYZ map uses linear triangulation
in parameter and angle. Specify the actual measured patch, since a
triangulation can span unobserved interior regions. Split disjoint patches.
A boundary covers a curve or an area. An isolated reading does not define
a mesh-independent temperature condition.

Use `unit: K`, `degC` or `delta_K` relative to `reference_temperature`.
A temperature field with `conduct: true` holds the prescribed nodes and
solves for the rest. Every conducting component needs an anchor. Heat
cannot cross a part junction unless a separate `thermal_joints` law
connects two sides. Give conductance in W/(m K), zero for insulation or
`perfect` for equal temperatures. Free edges are insulated. The global
weak form for a test temperature \(v\) is

\[
 \int_A \nabla_s v^T H(T)\nabla_s T\,dA+
 \sum_j\int_j h_j(v_a-v_b)(T_a-T_b)\,dl=0 .
\]

The [surface conduction model](https://doc.comsol.com/6.4/doc/com.comsol.help.heat/heat_ug_ht_features.09.103.html)
uses bilinear temperature interpolation. A skin has \(H=ktI\).
For plies, rotate each directional conductivity into the section axes
and sum the contributions times ply thickness. Direction 2 is opposite
increasing angle. Grids add axial conduction along each rib family from
the blade area divided by pitch. Iterate conductivity with temperature.
The [joint term](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEITNRefMap/simaitn-c-thermalinteraction.htm)
uses the common reference length once. The heat problem is one-way and
steady at each trial control. Inspect `model.temperature("cold")` for
the nodal field, interpolation and coverage labels, heat reactions and
iteration count.

### Expansion and strength

Temperature tables use absolute kelvin and linear interpolation. Extrapolation
of stiffness, conductivity and expansion is refused. Use instantaneous
coefficients by default. The extension is
\(a=\int_{T_0}^T\alpha(\tau)\,d\tau\). With `expansion: total`, supply
dimensionless free extensions on one common datum. Tensyl subtracts
the entry at the stress-free temperature. See the
[coefficient conventions](https://docs.software.vt.edu/abaqusv2025/English/SIMACAEMATRefMap/simamat-c-thermalexpan.htm).

For common isotropic expansion, a free scale change \(s=1+a\) requires
membrane strain \((s^2-1)/2\) in each direction and curvature change
\((1-s)b_0\). On a cylinder that gives \(a/R\) in the hoop direction.
The same correction enters the energy, its derivatives and fiber recovery.
See [natural forms under uniform dilation](https://arxiv.org/pdf/1611.06563#page=5)
and [the shell strain convention](../theory/shell-energy.md). For
dissimilar or direction-dependent free extension the code retains the
flat laminate approximation and flags curved thermal strength as unverified.

Material `kind: metal` takes `E`, `nu`, optional `density` and `alpha`.
Use `kind: ply` with `E1`, `E2`, `G12`, `G13`, `G23`, `nu12`,
`alpha1` and `alpha2` for an orthotropic layer. The layers of a
`laminate` wall run inward to outward. Each gives material, thickness
and angle. See [NASA RP-1351](https://ntrs.nasa.gov/citations/19950009349)
for the laminate equations.

Supply optional positive magnitudes in `limits`. The metal check uses
plane-stress von Mises against `yield`. Rib axial extremes can use
`rib_tension` and `rib_compression` or fall back to yield. Plies use
maximum stress in material axes on both faces with `Xt`, `Xc`, `Yt`,
`Yc` and `S`. Utilization is calculated before taking the envelope.
A missing or out-of-range allowable leaves partial coverage. Check
`strength.missing`, `unverified_curvature` and `findings` before drawing a
conclusion. All property data in the examples are illustrative.

## Branch from a converged state

```python
from tensyl import study

model = study.parse(study.example("taper")).prepare()
operating = model.solve("operating")
if operating.checkpoint is None:
    raise RuntimeError(operating.report)
saved = operating.checkpoint.json()
for name in ("firing", "alternative"):
    result = model.solve(name, restart=model.restore(saved))
    print(name, result.report["status"], result.report["events"])
```

A case without a parent starts at the original stress-free state. A child
inherits omitted controls. Supplied action factors and pressures are target
values. Set a factor or pressure to zero to unload. Each step interpolates
controls from the parent, solves the thermal problem, updates the section
and solves equilibrium from the last accepted deformation. Keep prescribed
thermal support fixed during interpolation. Checkpoints store the drawing,
state, final secant, controls and earlier sample records. Changing the
drawing invalidates a restart. Numerical subdivision can recover from a
failed step. An unresolved interval produces no restart for descendants.

Select `stability: true` for a sampled nonlinear static check. Tensyl takes
the smallest tangent work ratio relative to the unloaded elastic stiffness
on the constrained coordinates. A nonpositive ratio brackets a possible
loss, and a near-zero positive ratio remains a candidate. The bracket
belongs to the local case fraction. Refine `steps`, `subdivisions`, wall
elements, `angles` and `edge_levels` separately. A narrow event can fall
between samples. A failed interval gives no stability verdict.

With `buckling: true` the code forms a separate proportional estimate
by differencing tangents along the equilibrated mechanical increment
at two spacings. It holds the preload and temperature fixed. The factor
multiplies only the new increment. It is a linearized estimate on ideal
geometry. Inspect the governing mode, coverage and earlier allowable
crossings before using it. See the [independent cylinder comparison](../validation/stage.md#separate-the-two-lips-of-an-interrupted-joint).
