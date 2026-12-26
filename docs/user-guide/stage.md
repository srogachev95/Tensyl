# Work with a stage

Start with the [joined vessel](assembly.md). Here two barrels
and a common dome meet at one ring.
Keep one assembly and give each fluid boundary a name. This lets you
change one cavity pressure and follow the reaction through both barrels.

See the [mesh and load refinement results](../validation/stage.md) for
the complete example and its independent checks.

A common dome belongs to two pressure boundaries and one structure. Name each
part once. Attach a specific end of the part to a ring. All ends on the ring
meet at one axial station. The pole of an aft-facing dome is its start. Its
rim is its end. The shell itself can extend into the previous barrel's axial
range.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.3, density=2700)
skin = ts.prepare(ts.Skin(thickness=0.01, material=metal))
def shell(surface):
    return ts.Shell(surface=surface, section=skin, elements=12)

head = shell(ts.EllipsoidalHead(radius=1, depth=0.5, end="start"))
front = shell(ts.EllipsoidalHead(radius=1, depth=0.5, end="end"))
barrel = shell(ts.Cylinder(1, 2))
stage = ts.Assembly(
    {"aft": head, "first": barrel, "dome": head, "second": barrel, "front": front},
    rings={
        "mount": ts.Ring("aft.end", "first.start"),
        "common": ts.Ring("first.end", "dome.end", "second.start"),
        "top": ts.Ring("second.end", "front.start"),
    },
    cavities={
        "aft": ts.Cavity("aft", "first", "dome"),
        "forward": ts.Cavity("dome", "second", "front"),
    },
)
print(stage.layout.faces, stage.layout.volumes)
dome = stage.isolate("dome")
print(dome.layout.cuts)
```

The aft volume is 2π m³. The dome displaces the same volume as the aft
head adds. The forward volume is 8π/3 m³. Pressure on the common dome is
positive from the forward tank and negative from the aft tank. The cavity
traversal chooses signs to give positive enclosed volume. Check clearances
on the actual drawing. A closed traversal alone cannot exclude self-intersection.

Isolating the dome retains the name `common` as an exposed cut. A contiguous
slice such as `stage.isolate("first", elements=slice(2, 6))` retains the
physical profile over those four elements. New cuts have the names
`first.start` and `first.end`. The selection has its own axial origin.
An open cavity has no inherited pressure. Supply the test conditions explicitly.

## Apply an action and inspect a joint

```python
import numpy as np

model = stage.prepare(supports={"mount": ts.Edge.clamped()})
state = model.solve(loads=[ts.Action("top", axial=10000)])
joint = state.connection("common")
print(joint.totals())
print(joint.resultant())
print(joint.at(theta=np.deg2rad([0, 90])))
print(joint.balance())
print(state.at("first", u=0.5).membrane_force)
print(state.strength())
```

For an axial force of 10 kN the two barrels exert opposite 10 kN
actions on the common ring. The unloaded dome has zero net axial
transfer. Each branch can still carry bending and radial actions.
The signs are branch on ring. `totals()` integrates in the rotating ring
basis. `resultant()` resolves forces and moments about the reference
ring center in fixed axes. `balance()` is the residual per radian in
the retained Fourier basis and includes supports and directly applied loads.
Use `joint.applied` and `joint.reaction` to inspect those contributions.
At a specified angle, forces and moment are per unit reference ring length.
Slips are in the transported ring frame. Local moment is conjugate to ring
rotation. Use reference resultants as nominal actions under large motion.

For bending, call `model.fourier([0, 1])` and use
`ts.Action("top", order=1, axial=2*M/R)`. An order n action is the
amplitude divided by 2π per radian, times cos(nθ − phase). Retain enough
harmonics to resolve the nonlinear response.

Pass `attachments={"dome.end": ts.Attachment(radial=k, rotation="free")}`
to a ring to let the dome slip radially against stiffness k and rotate.
Independent stiffnesses and the optional coupled 4 by 4 matrix are per
unit reference ring length. The ring radius defaults to the largest radius
at the junction. The solver transports the offset under the moving hoop
triad. A rigid junction shares translation and rotation while allowing
different side stretches and shears. Each exposed cut needs an explicit
`Edge` or elastic `Attachment` to ground. See
[the stability check](../theory/branched-shells.md).

## Load two tanks

Use one pressure datum for the tanks and their surroundings. These examples
use metres, seconds, kilograms, pascals and newtons. Positive prescribed
acceleration is toward larger x, so liquid settles aft. The head at a wet
point is density times acceleration times (level − x).

```python
case = ts.Case(
    name="ascent", acceleration=12, ambient_pressure=90000,
    cavities={
        "aft": ts.Fill(density=900, level=7/6, ullage_pressure=180000),
        "forward": ts.Pressure(pressure=160000, gradient=-12000),
    },
)
wet = model.solve(case)
print(wet.liquids["aft"])
print(wet.pressure("dome", u=0.5))
print(wet.connection("mount").reaction[:, 0] * 2*np.pi)
```

Set `level` before the solve, in the same axial coordinates and length
units as the stage. In this drawing the aft head holds π/3 m³. Another
2π/3 m³ in the cylindrical section puts the plane at x = 0.5 + 2/3 m.
The plane stays there during Newton iterations, load steps and stability
checks. The wall can move through it, so the reported volume and mass
can change. For the same reason, use the **current** liquid mass when
checking the support reaction.

For negative acceleration the liquid lies on the larger-x side. At zero
acceleration only gas pressure acts. The reported volume then uses the
smaller-x side by convention. Use `Pressure` for gas alone or a full
cavity. A partial fill must intersect the cavity. A capability test that
loses this intersection reports `invalid_inventory`.

Use the same `level` field in YAML and JSON. Remove `fill_control` and
replace the former `mass`, `volume` or `fraction` with the station for
that case. There is no mass-conserving level search, sealed-liquid
constraint, slosh, lateral acceleration or gas law. To include shell
inertia set `dry_inertia=True`. Supply additional ring masses in
`masses`. The pressure head already accounts for liquid weight.

Use `Pressure(pressure=p, head=...)` for ullage plus direct head. A gradient
acts at current x. A `Profile` uses reference x with a value at every station
for linear interpolation or one per interval for steps. A shared wall sees
the signed sum of the two face contributions. An omitted cavity is at
ambient pressure. A named `walls` entry replaces the net pressure and leaves the wet volume calculation intact. The field
`increments` adds a uniform differential. A ring seal bridges the two
moving surfaces across a gap. Name the required seals on the cavity.

On a cut barrel supply `ends={"mount": "closed", "common": "closed"}`
with `walls={"first": p}` for planar, pressure-loaded virtual disks.
Choose `"wall_only"` individually to omit a disk. The end thrust on a
circular cylinder is then absent at that end. A tapered wall still has
axial pressure work. A free edge may give a nonsymmetric tangent.

## Test a component and the complete stage

```python
clamped = dome.prepare(supports={"common": ts.Edge.clamped()})
test = ts.DeltaPressure(
    target="dome", through=-50000,
    ends={"common": "wall_only"}, reaction="common",
)
print(clamped.fixture(test))
isolated = clamped.capability(test, orders=range(21))
installed = ts.DeltaPressure(target="dome", through=-50000, reaction="mount")
loaded = model.capability(installed, preload=case, orders=range(21))
for run in (isolated, loaded):
    print(run.status, run.bracket, run.bound, run.diagnostic)
    if run.event:
        print(run.event.state.pressure("dome", u=0.5))
        for mode in run.modes:
            print(mode.order, mode.peaks, mode.participation)
```

The input is a change in differential pressure. For the installed test the
ullage controls stay fixed. The hydrostatic contribution can still change as
the structure moves. Specify all axial reaction supports when the wall carries
net axial pressure thrust. Tensyl sums the signed projected areas of all
selected faces and closures. The heads of a closed tank cancel, so you can
test the free tank without inventing a support. Use
`DeltaPressure(target=tuple(tank.parts), through=-80000)` for a single
closed vessel whose faces all point outward. The fixture reports each
reference area and the resulting net thrust. See
[rigid motion and equilibrium](../theory/branched-shells.md#a-free-vessel).
The solution uses current area and the specified restraints. A closed disk
is available only at a real cut. Naming a reaction support does not add a
second force. Read actual support reactions at both ends of the bracket.

Use `ts.Action("top", axial=-1e6)` for applied compression. A single
amplitude gives the signed load. For combined actions the answer is the
factor multiplying all components. Use `preload_loads` for fixed actions.
A membrane force, in force per length, is available separately at each
station. For a bending test use a Fourier equilibrium containing order one.
The solver equilibrates the enlarged coupled basis requested for stability.
An axisymmetric equilibrium uses independent perturbations including order zero.

| Status | Interpretation |
|---|---|
| `instability` | A constrained tangent lost positive definiteness. |
| `static_divergence` | A nonsymmetric tangent crossed a static singularity. Earlier dynamic instability is possible. |
| `turning_point` | The load turned along the equilibrium path with an order-zero crossing. |
| `tested_bound` | No loss observed through the bound at the sampled steps and orders. |
| `unstable_preload` | The initial state already failed the stability check. |
| `invalid_inventory`, `unresolved` | Inspect the diagnostic, rejected steps and last stable point. |
| `linear_estimate`, `no_estimate` | The incremental pencil gave a prediction within the bound or none. |

The default method follows nonlinear geometry with elastic walls. Set
`method="linear"` for a first-order prediction about the equilibrated
preload. Set `continuation=20` to trace up to twenty later steps. The
first event remains available if a later step fails. Each requested load
interval includes a midpoint. Narrow losses between samples can be missed.
Double `steps`, increase the mesh with `refine()` and extend the order range
separately. Check for ties and peaks at the highest order. A peak tuple gives
normalized displacement magnitude, part station and azimuth. Participation
measures integrated squared displacement. Neither identifies a failed part.
These ideal elastic results exclude material collapse and empirical knockdowns.

## Keep the stiffness of the omitted hardware

```python
proof = ts.Case(name="proof", cavities={"aft": 1e5, "forward": 2e5})
installed_state = model.solve(proof)
supported = model.extract("dome", state=installed_state, orders=range(11))
reference = supported.solve()
print(reference.connection("common").reaction)
print(supported.restraint.omitted, supported.restraint.cuts)
test_result = supported.capability(test, orders=range(11))
```

Omit `state` to extract unloaded stiffness. A supplied equilibrium sets
the reference actions, motion, pressure field and tangent. The fixture
keeps that preload automatically. Cut actions and the motion at one
cut can depend on another cut. Use the full assembly when the omitted
parts may soften or become unstable. Re-extract after changing the
installed geometry, supports or sections. When the requested orders
add waves to a coupled equilibrium, Tensyl repeats the installed solve
at the original loads before condensing the wider tangent. A partial fill
that crosses the selection requires a separate prescribed pressure
preload because the retained faces no longer enclose the cavity.

## Compare drawings

```python
wall = ts.Skin(thickness=0.01, material=metal)
population = model.designs({"dome": ts.SkinSweep(wall, thickness=[0.009, 0.010, 0.011])})
rows = population.solve(case, probes={"hoop": ts.Probe("dome", "N22", u=0.5)})
limits = population.capability(installed, orders=range(11), steps=3)
replay = population.design(2).solve(case)
print(rows, limits, replay.at("dome", u=0.5).membrane_force)
```

For the grid in the packaged example, `state.at("lower", u=0.32).load_split()`
returns all six section resultants per unit width carried by the sheet and
each rib family. The regression check separately integrates skin stresses
and adds the recovered beam actions divided by their actual pitches. Include
the eccentricity times the axial force in the beam moment.

The population accepts the same sheet, grid and prepared section catalogs
as a chain. Use `chunks` for a bounded stream of Polars tables and
`candidates=[2, 0]` to replay original drawing IDs in a different order.
The prepared interpolation, ring coordinates and reference pressure strips
are shared. Each design gets fresh stiffnesses and solves its own nonlinear
path. Invalid drawings keep their ID and diagnostic. For an event, probes
read the event state. Otherwise they read the last stable state when one
exists. Save the test, order range and preload with the table. A mode
switch, moving wet boundary or change of connectivity needs independent
perturbation checks. The stage interface does not offer analytic gradients.

## Run the packaged drawings

```bash
tensyl example stage > stage.yaml
tensyl validate stage.yaml
tensyl run stage.yaml --format text --html stage.html
tensyl run stage.yaml > stage.json
tensyl example sleeve | tensyl run - --format text
```

The common-dome study includes an unpressurized skirt, two propellants,
service strength, an isolated dome, a pressure bound, two installed pressure searches, a
frozen support and a barrel compression test. The shorter sleeve study
joins the inner flange and outer tube at two rings. The upper ring has
an annular seal. The lid carries pressure and the top ring carries axial
compression. Inspect the same studies in Python with
`uv run --extra solver python docs/examples/scripts/stage.py` in the checkout.

In `tensyl.study/v1` use `stage.rings`, `stage.cavities`, `stage.supports`,
`stage.orders` and `stage.cases` together. Each service job names a case.
A capability job can name a preload and a selection of parts with explicit
supports or extraction. The report includes the source digest, normalized
input, oriented faces, applied actions, reactions per radian, mode evidence
and missing-result diagnostics. For a pressure test, see the three sampled
stations in the event and stable point records. Reconstruct a full field
with `study.run(study.parse(report["input"])).objects`. The HTML file displays
service fields, event or last stable equilibria and the recovered mode
shapes. Choose **Part only** to inspect a hidden dome. The toggle changes
the 3D view only. The meridian plot and calculated participation still
cover the assembly. Expand a job table to see the per-part peak locations
or the integrated branch actions.

SI study files use m/s². In-lbf study files use lbm and in/s². The study
reader divides acceleration by 9.80665/0.0254 in that system for force and
head calculations. With the direct Python API use coherent units throughout.
The packaged meshes illustrate setup. Refine them before using the loads
in a sizing comparison.

### Balance the test thrust locally

Use `ts.DeltaPressure(target="dome", through=-50000, balance_at="common")`
in the installed model to apply an equal and opposite axial load at the
rim. This force follows the changing projected area. It acts uniformly
and leaves translation and rotation free to respond to the surrounding
hardware. The operating pressure stays in place. Use `reaction="mount"`
to transmit the full test thrust to the support instead. Specify only one
path. The pressure audit separates disk thrust, wall and cavity resultants,
the balancing action and the inertia of each dry mass. Look for
`unassigned_gap` if two seals surround an unassigned sleeve volume.

A mode includes relative end motion as well as its shell displacement.
Use `mode.slip("dome.end", theta=0)` for axial, radial, hoop and rotation
components with the same normalization as the peak. An
`unresolved_mode_cluster` finding means another direction within the
same block is close to singular. Refine the basis and the load interval
before assigning separate mode shapes.

## Pads and distributed actions

Use the same angular drawing on a wall, connection or load. Each pad in this
example is 0.12 radians wide. Angles increase from the positive transverse
y axis toward z. Axial force is positive toward increasing x.

```python
import tensyl as ts

pads = ts.Pattern(count=4, span=0.12, angle=0.1)
law = ts.Attachment(pattern=pads, axial=2e8, radial=2e8,
                    circumferential=1e8, rotation="free")
joint = ts.Ring("barrel.end", "sleeve.start", attachments={"sleeve.start": law})
push = ts.Action("sleeve.end", axial=-10000, pattern=pads)
```

The action distributes a total of 10000 over all four arcs. For a force or
couple per unit reference arc length set `measure="per_length"`. Use a
single arc to load just one pad. Independent actions add. The four local
components are axial, radial, hoop and rotation about the hoop tangent.

The spring law acts per unit length on the common ring. Its finite terms
vanish in the gaps. A direction left at `"rigid"` ties that direction
around the **whole** circle. Set it to `"free"` for a release. A coupled
positive semidefinite matrix replaces all four directions. A discrete
attachment always needs a finite stiffness.

On a solved connection, `at(theta=...)` includes the projected forces and
the `traction_*` fields evaluated from slip and the pad law. The latter
vanish in the gaps for finite directions. `pads()` integrates that law on
each pad using the attached end radius for the moment arm. These are
reference moments about the ring center. Continuous constraint forces
appear in `totals()` and `resultant()`. At finite rotation use the
generalized branch forces for equilibrium checks.

For a chain, `ts.RingLoad(at="end", pattern=pads, cosine=(-10000, 0, 0))`
applies the same total in the three translation directions. Without a
pattern the cosine and sine components remain amplitudes per radian.
Attach a ring in a stage to apply a distributed couple.

Try `tensyl example patterned | tensyl run --format text` to load one arc
on a wet common-dome stage with a six-land barrel and four mounting pads.
The supplied drawing fixes orders zero through six for a short replay.
The top action breaks the rotational symmetry. Remove the stage orders
for automatic refinement and inspect the service job's convergence history.

## Choose a stability window

For an existing nonlinear equilibrium, `state.stability(orders=range(13))`
checks the static tangent at that load. The result lists the order groups
in `blocks` and their corresponding entries in `positive`. An axisymmetric
drawing tests each order independently. A coupled check re-equilibrates
on the wider space and tests it as a single block. Omitting `orders`
screens the configured window once. Use a capability path to locate an
earlier crossing or compare nested windows. An unsymmetric pressure
tangent returns `positive_definite=None`. Only a path can apply the
static divergence check. Pass `orders` to `population.solve` for
`checked_orders` and `orders_positive` in every service row. Inspect
the equilibrium convergence flag separately.

Omit `orders` in a capability query to test the whole angular window.
For example, run `stage.capability(test, accuracy=ts.Accuracy(max_order=24,
max_pairs=12))`. An axisymmetric stage can check independent perturbations
through 24. A patterned stage couples both phases of every order through
12 in this example. Increasing either limit leaves the meridian mesh fixed.
The Fourier restriction applies to the motion. Loads and stiffnesses
retain their physical arc boundaries at every refinement.

The search repeats the entire preload and test path on two nested spaces,
including all intermediate load samples. The second space reaches the
configured limit. The spacing is at least the guard width when the budget permits.
Compare critical inputs, the weight at the upper edge of the spectrum
and the force, motion and work checks at the governing state. A coincident
cluster keeps its diagnostic. Inspect the mode participation, peak
location and any ties before interpreting a change in governing order.

Inspect `result.convergence.table()` for the windows and estimates.
A search that runs out of angular resolution retains its sampled event
and bracket with status `unresolved`. It withholds `critical` and
`bound`. A linear prediction stays visible as an estimate. A stable
tested bound says nothing about higher loads or excluded waves. Explicit
`orders` replay a prescribed calculation without an automatic certificate.

For a cut, widening the basis repeats the reduction from the installed
drawing at the original reference loads. Its affine law stays fixed along
the test. The stiffness includes coupling between all retained cut rings
and harmonics. A partial fill spanning a cut still requires prescribed
preload pressures.

On a chain, omit orders in `linear_buckling()`, `stability()` or
`buckling(increment)` for a full-circle trial window. A repeated
equilibrium can use a sparse sequence of orders while buckling includes
all phase families. A trace uses the same physical angular pattern
throughout each replay. Check its convergence before interpreting
`path.buckling()`. This is a finite spectral search on the supplied mesh.

### Verify a minimum pressure

For the isolated dome above, the signed test runs to −50,000 Pa. A
minimum requirement can stop it earlier. The preload stays fixed and
the target is the signed *additional* pressure.

```python
check = clamped.capability(test, required=-20000, accuracy=ts.Accuracy(max_order=12))
print(check.requirement, check.bound, check.critical)
```

Read `check.convergence.quantity("bound")` for the signed limit, quality
and next action. If both searches reach a target, the change in critical
load remains unknown. For a patterned stage, the current search records
the sign of stability at each sample without measuring the distance to
instability. That evidence earns an estimated bound and leaves the
requirement unresolved. Inspect the two windows and the signed loads in
`check.convergence.history`. Widen the search on a finalist and use a
separate capacity test if a measured crossing is needed.

A verified stop gives `"pass"`, the tested bound and an empty critical
load. An earlier verified instability gives `"fail"`. A bracket touching
the target, missing angular evidence or a linear prediction leaves the
decision `"unresolved"`. Explicit orders are for replay. They carry no
automatic verdict. Omit `required` when comparing actual capacities.
A request for continuation keeps the full path. On an assembly chain,
use `buckling(increment, required_factor=0.6)` for a proportional test.
The study file uses the same option names.

Automatic capability repeats the preload, accepted nonlinear samples
and bracket on both angular spaces. The finer search doubles the load
interval count. Its history gives accepted and rejected steps, tested
orders, the signed bracket or bound, and equilibrium checks. For
cyclic shell chains the family ratios include symmetry-breaking modes.
A mode can remain ambiguous at a resolved load. A sampled search can
still miss a crossing between adjacent samples.

For a patterned stage with a detected mode, inspect
`run.convergence.history[-1]["mode_errors"]`. Tensyl transfers the left
and right displacements to more harmonics, applies the larger tangent
or linear pencil and measures the residuals in the elastic work norm.
The two errors agree for a symmetric pencil. Pressure can produce a
nonsymmetric tangent, so the larger of the two errors governs.

When the selected harmonics, walls, pads and actions all repeat, the
enriched stage equilibrates one common sector. `state.model.repeats`
gives its multiplicity. `connection.pads()` reports each physical pad
around the complete ring. The automatic buckling search includes order
one, restoring the whole circumference for symmetry-breaking modes.

## Give each elastic arc its own stiffness

Use separate names when two groups on the same rim have different stiffness.
Here the first arc crosses the azimuth seam. The second has twice its axial
stiffness. The uncovered angle carries no direct attachment load.

```python
import math
import tensyl as ts

def pad(center, stiffness):
    return ts.Attachment(
        pattern=ts.Pattern(angle=center, span=math.radians(80)),
        axial=stiffness, radial=2e8, circumferential=2e8, rotation=1e5,
    )

joint = ts.Ring("lower.end", "upper.start", attachments={
    "upper.start": ts.Attachment(arcs=(
        ("front", pad(0, 1e8)),
        ("back", pad(math.pi, 2e8)),
    )),
})
```

Choose finite stiffness or a release in each direction of each named arc.
The strain energy is the integral of \(d^T K d / 2\) over its reference
length. The slip components and stiffness units follow the single pad
convention above. Use `connection.pads()` for the integral by name and
`connection.at(theta=...)` for the physical spring traction. A truncated
Fourier reconstruction of the branch force can oscillate across the edge.
A rigid direction on the original single patterned attachment still acts
around the entire rim. To tie individual arcs and let the edges open
between them, use a [shell drawing](drawings.md).
