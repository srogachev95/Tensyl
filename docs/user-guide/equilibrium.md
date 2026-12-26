# Solve a pressurized tank

The hoop line force at the center of a long cylindrical barrel should
be close to pressure times radius. Near a head the change in curvature
also bends the wall. Solve the joined vessel before sampling either region.

In the source checkout run
`uv run --extra solver python docs/examples/scripts/vessel.py`.

```python
--8<-- "docs/examples/scripts/vessel.py"
```

The example uses the [bounded assembly](assembly.md) with uniform 2 mm
aluminum skins. At 40 kPa and a radius of 1.5 m the membrane estimate
gives 60,000 N/m. The nonlinear calculation gives about 60,004 N/m at
midspan. Both barrel ends move inward about 0.10 mm where the heads
restrain them. A point query evaluates the displacement field and its
derivatives inside the element. `u` is the part's normalized parameter.
Use the part name to choose a side of a joint and `side="left"` or
`side="right"` for the side of an internal mesh node.
Use `solution.joints()` to see the largest sampled angle in radians
between deformed normals at each section change.

## How the ends are loaded

A pressure case uses internal minus external pressure on the
[pressure face](assembly.md#locate-the-pressure-surface), which defaults
to the reference surface. The volume potential supplies the end thrust of the two heads.
For a standalone cut cylinder, say explicitly whether it has sealed
ends. The current pressure model requires planar closure disks at open
cuts. The disks do pressure work and have no material stiffness.

```python
cut = ts.Assembly({"barrel": tank.parts["barrel"]})
test = cut.prepare(start=ts.Edge(axial=True), end=ts.Edge())
combined = test.solve(ts.Case(
    name="sealed compression",
    pressure=40_000,
    caps=True,
    axial_force=-120_000,
))
```

The extra axial force is a balanced pair of total end forces in N,
positive in tension. For prescribed motion restrain both axial ends and
set `extension`, positive for increasing length. A clamped end fixes the
three displacements and wall rotation. At a pole omit the edge condition.
Regularity sets transverse translations and the axial displacement slope
to zero. The order-zero solution removes unrestrained rigid translation
and spin by choosing an axial and a circumferential datum.

Use `delta_temperature` for a uniform change over every part. All
sections then need known thermal expansion. To load an orthogrid, attach
a [prepared section](prepared-wall.md) at its datum. Call
`state.rib_forces()` for rib forces at the requested stations. Components
use the local axes, with extension positive. Resultants are conjugate to
reference strains. `state.radial` is a displacement away from the axis.
On a sloping face it differs from the normal displacement.

## Load a full tank with a pressure gradient

```bash
uv run --locked --extra solver tensyl example hydrostatic > full.yaml
uv run --locked --extra solver tensyl run full.yaml --html full.html --format text
```

This drawing has a 4 m barrel, two hemispherical heads of radius 1.5 m,
3 mm skins and **outward** ribs. Pressure acts on the smooth inside face
1.5 mm below the datum. The aft head-to-barrel ring is held axially.
The signed pressure difference is 194 kPa at the original origin and
decreases by 18 kPa per metre toward the forward pole.

```python
from tensyl import study

drawing = study.prepare(study.parse(study.example("hydrostatic")))
state = drawing.model.solve(drawing.cases["full"])
print(state.at("forward", u=1).pressure)
print(state.at("barrel", u=0.5).membrane_force)
print(state.support_reactions)
```

Specify `ts.Case(name="full", pressure=194000, pressure_gradient=-18000)`
to use this load in Python. The two inputs define one [spatial
field](../theory/shell-energy.md#axial-pressure-gradient). `case.pressure_at(x)`
evaluates it at any physical x. `state.at(...).pressure` follows the
loaded face and includes its normal offset. For linear geometry, readings
refer to the original pressure face. With a gradient you must explicitly
hold axial motion at a cut or joint. The otherwise arbitrary translation
datum cannot stand in for a physical support.

In this example the enclosed volume grows by 0.05527 m³. The signed
pressure force is −762.622 kN and the reaction is +762.622 kN.
`state.first_moment_change()` gives 0.16998 m⁴ about the original origin.
The hoop resultant is 196.16 kN/m at barrel midspan. The second job
raises outside pressure uniformly from this equilibrium. With 160, 320
and 480 elements, orders 0 through 160, `rtol=1e-5` and `tolerance=1e-8`
the observed order-six crossing lies between **169.958 and 169.961 kPa**
of *additional* outside pressure. The packaged study uses a wider
bracket and checks through order 80. The gradient stays fixed on this path.

Use this prescribed field across a sealed cavity with no internal free
surface. The example holds pressure at the origin and gradient fixed as
the tank changes volume. It supplies no fluid mass constraint, inertial
relief, slosh, moving fill line or liquid density model. Check the
pressure range and whether the chosen supports and load controls
describe the application.

## Convergence and scope

The current equilibrium uses the rotationally uniform Fourier block,
including circumferential displacement. The [energy](../theory/shell-energy.md)
allows finite rotation with small elastic material strains. The pressure
surface defaults to the section reference. Keep an eye on the scale
of rib pitch and depth relative to curvature and strain gradients.
Resolve the web or use a shear-flexible model when the thin-shell
assumptions are insufficient.

The default solve updates the tangent at each Newton iteration.
`geometry="linear"` uses the unloaded tangent. `steps` divides a
nonlinear case into proportional load increments. `solve_many` keeps
case names and order. Supply the optional ring actions in a `loads`
mapping keyed by case name. The `accuracy` controls apply to every
angular solve in the sequence. Enable `warm_start` only for cases expected to
follow the same branch. A warm start supplies a displacement guess,
without superposing any loads from the preceding case.

Inspect `iterations`, `residual` and `correction` on the solution.
The correction is the largest slope change or translation change
divided by a characteristic length. The relative force check scales
moments by the same length and uses load magnitudes appropriate to
pressure, force, temperature and imposed extension. The rows of
`reactions` are the start and end, with integrated forces and conjugate
moments in nodal order (axial translation, tangent slope, radial
translation, normal slope, circumferential translation and slope).
A free coordinate has no reaction.

A failed solve raises `ts.ConvergenceError`. A positive definite
axisymmetric tangent by itself says nothing about higher circumferential
orders. Refine the meridian near transitions and examine competing
instability modes before drawing design conclusions.
