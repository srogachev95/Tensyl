# Which dimensions matter?

Start with the variables you can actually change. For example, when
you change the gauge of an integrally machined skin at fixed total
height, the web gets shorter. When you change the blade width, only
part of the extra strip adds mass. The intersection already contains
material.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6)
wall = ts.Orthogrid(
    skin_thickness=0.003, total_height=0.025, material=metal, side="inward",
    stringers=ts.Ribs(width=0.002, pitch=0.090),
    rings=ts.Ribs(width=0.0025, pitch=0.120),
)
section = ts.prepare(wall)
slope = section.derivatives()["stringer_width"]
print(slope.areal_mass, slope.abd[0, 0])
wider = section.resize(stringer_width=0.0022)
print(wider.areal_mass - section.areal_mass)
```

The derivative of areal mass here is
\(2700(0.025-0.003)(1-0.0025/0.120)/0.090=646.25\) kg/m³.
An extra 0.2 mm adds 0.12925 kg/m². The axial stiffness contribution
is additive even at a crossing. Its width derivative is \(E h_\mathrm{web}/p\).
See the [orthogonal strip energy](design-sweeps.md).

`section.dimensions` gives the dimensional inputs. Each
`section.derivatives()` entry contains the derivative of `abd`, `As`,
`areal_mass` and the six thermal resultants per unit temperature change
in `thermal`. Unknown mass or expansion gives `None`. For a centered sheet,
\(A\) scales with gauge and \(D\) with its cube. For orthogrids the
solver evaluates the analytic strip expressions with independent
[complex steps](https://epubs.siam.org/doi/10.1137/S003614459631241X)
and compares the results with centered differences of rebuilt general
energy sections in tests. The reference stays at the orthogrid skin midplane.

For a sheet with signed outward midplane offset `z`, moving the sheet
changes the coupling and bending stiffnesses at the reference. The
derivatives with respect to offset are `dB = A` and `dD = 2 B`. The
outer and inner stress readings move with the sheet. To keep the outer
face flush at a fixed height `face`, use
`ts.SkinSweep(sheet, thickness=t, offset=face - t/2)`. For a response
`f`, combine the two partial derivatives as
`df/dthickness - 0.5 * df/doffset`. The outer fiber then stays in place
and the equilibrium still changes. The shell reference, pressure surface
and mass per reference area for a given gauge stay fixed.

## Use the same dimensions across an assembly

```python
model = ts.Assembly({
    "barrel": ts.Shell(surface=ts.Cylinder(1.5, 4), section=section, elements=64),
}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
print(model.dimensions)
print(model.mass_gradient())
candidate = model.resize({"barrel.stringer_width": 0.0022})
print(candidate.assembly.mass - model.assembly.mass)
```

An assembly names each variable `part.dimension` in drawing order.
`resize` changes only the specified values and reuses the meridian,
quadrature and supports. Existing equilibria still refer to the old
model. The mass gradient integrates the flat areal mass on that same
reference area. Use continuous thickness and pitch for a smooth design
study. Rebuild for available stock or integer counts and analyze those
specific choices. General cells and imported matrices can be fixed
parts of the structure. Use `SectionSweep` for their discrete choices.

## Differentiate a solved shell

A change of rib height moves the tip even if the strain and curvature
stay the same. It also changes the stiffness of the shell and the loads
that reach the tip. The two effects can have opposite signs.

```python
--8<-- "docs/examples/scripts/sensitivity.py"
```

Run `uv run --extra solver python docs/examples/scripts/sensitivity.py`.
Each row of `result.jacobian` is one response, each column one variable.
`result.responses` and `result.variables` give the order. `result.values`
and `result.inputs` give the expansion point. Use `result.gradient("tip")`
for a named mapping or `result.table()` for a Polars table including
the fixed-coordinate `direct` term, `redistribution` through the shell
and their signed sum `derivative`. The `positive_definite` field refers
to the space used for equilibrium. Check wider orders separately.

By default `state.linearize(targets)` selects the drawing dimensions.
Use `wrt` to set the column order. `pressure`, `pressure_gradient`, `axial_force`, `extension`
and `delta_temperature` are available when the restraints, temperature
data and closure admit them. In a coupled solve, `load.0.scale` is a
dimensionless multiplier of the first action in `state.loads`, evaluated
at one. This scales its signed components together and holds the other
loads fixed. These built-in inputs keep the meridian, mesh, supports, angles,
material, section datum and probe coordinates fixed. The evaluation
point on the selected face moves with its thickness or rib height.

### Read the derivative in the context of the mesh

For the joint probe in the example, changing total height by 1 mm would
give the following **first-order** changes in tip stress in MPa.
Positive means more tensile. Each row uses one equilibrium and a
sensitivity calculation. Repeat the analysis after a finite design change.

| Meridional elements | Direct | Redistribution | Total |
|---:|---:|---:|---:|
| 32 | −0.561 | +0.662 | +0.102 |
| 64 | −0.535 | +0.587 | +0.052 |
| 128 | −0.526 | +0.560 | +0.034 |
| 256 | −0.523 | +0.552 | +0.029 |
| 512 | −0.522 | +0.550 | +0.027 |
| 1,024 | −0.522 | +0.549 | +0.027 |

A good derivative of a coarse solution can be misleading. At 32 elements
the analytic derivative agrees with a centered difference of two full
solves to about two parts in a billion using a relative step of 0.0001.
The refined derivative is about a quarter of the coarse prediction.
Check the sign, scale, mesh and [local validity of smearing](resolution.md).
Use a separate detailed analysis for attachment stresses.

### Clustering at the joint

For the same problem, put the shortest elements at the change of
section. Run `uv run --extra solver python benchmarks/sensitivity.py`
to reproduce the step-size, uniform-mesh and graded-mesh checks.

```python
graded = model.remesh(cluster={"base": "end", "tube": "start"})
reading = graded.solve(case).linearize(targets, wrt="tube.total_height")
print(reading.gradient("tip"))
```

| Meridional elements | Tip stress (MPa) | Derivative (MPa per mm) |
|---:|---:|---:|
| 32 | −4.80205 | +0.027022 |
| 64 | −4.79994 | +0.026785 |
| 128 | −4.79975 | +0.026765 |
| 256 | −4.79968 | +0.026759 |
| 512 | −4.79966 | +0.026757 |

In this problem 64 clustered elements agree with 512 to about 0.11%
in the derivative. An earlier unrestricted quadratic spacing gave
an unresolved derivative at 256 elements and failed equilibrium at 384.
The [spacing floor](assembly.md#resolve-a-short-boundary-layer)
keeps the minimum parameter interval proportional to \(1/N\).
Inspect the residual and verify any governing short waves independently.

### What is differentiated

Let \(q\) denote the independent free coordinates, \(x\) the selected
variables and \(R(q,x)=0\) the equilibrium equations. For a reading
\(J(q,x)\), differentiate the constrained equations at the converged
state. The discrete adjoint follows the
[derivation of Giles and Pierce](https://people.maths.ox.ac.uk/gilesm/files/ftc00.pdf#page=4).

\[
K=R_q,\quad K^T z=J_q^T,\qquad
\frac{dJ}{dx}=J_x-z^T R_x.
\]

The solver differentiates the same pressure potential, joint kinematics
and thermal work used to solve the shell. A prescribed extension enters
both the station evaluation and the equations at the neighboring free
coordinates. Complex steps differentiate the smooth local metric and
curvature map. The force derivative at fixed coordinates uses the
affine dependence of internal work on stiffness, thermal load and pressure.
The field gradient includes both phases and pole constraints.
For a [longitudinal land](lands.md#how-does-the-response-change-when-the-land-moves),
the derivative includes the change in integration limits when the
strip rotates or changes width.

The direct solver shares the symmetric band factorization across all
right hand sides. With `method="direct"` solve \(Kq_x=-R_x\) and use
\(J_x+J_q q_x\). With `method="adjoint"` solve for the multipliers
instead. The default chooses the smaller number of right hand sides.
The direct `residual` is the worst relative infinity norm of the
linear system residuals. A [Krylov equilibrium](coupled.md#choose-the-equilibrium-solver)
uses the same operator for its sensitivities and reports the worst relative
Euclidean residual in the unloaded elastic metric. Neither residual
measures conditioning.

The result is a derivative on the current regular equilibrium branch.
Recheck near buckling, where the tangent can become singular. A fixed
probe does not differentiate a maximum across interchangeable stations
or cases. At zero equivalent stress use a signed component. The von
Mises norm has no unique gradient there.

## Critical load on a single mode branch

Change pressure while keeping the magnitude and direction of the
compression increment fixed. The shell equilibrates at the combined
load each time. Use the [pressure and compression fixture](stability.md)
to differentiate the dimensionless multiplier.

```python
--8<-- "docs/examples/scripts/critical.py"
```

`check.linearize()` defaults to the drawing dimensions. Use
`preload.pressure` for the effect of holding a different pressure
while applying the same compression. `increment.axial_force` changes
the load represented by one unit of multiplier. This distinction also
applies to extension and temperature. The signed force is negative for
compression, so the derivative of its critical **magnitude** with
respect to gauge is \(-F_\text{increment}\,d\lambda/dt\) for this
example. Include any derivative of the load itself when changing its
definition.

The following values are for the specified capped, restrained fixture.
Each search checked orders 0 through 34. Re-run with a relative bracket
of \(10^{-6}\) and change `elements` to reproduce the refinement trend.

| Elements | Order | Factor | Factor derivative per m of gauge | Factor derivative per Pa of preload |
|---:|---:|---:|---:|---:|
| 8 | 12 | 0.94260 | 606.41 | 8.54 × 10⁻⁷ |
| 16 | 12 | 0.90147 | 594.02 | 2.13 × 10⁻⁷ |
| 32 | 11 | 0.88897 | 581.10 | 9.98 × 10⁻⁸ |
| 64 | 11 | 0.88735 | 580.52 | 9.64 × 10⁻⁸ |
| 128 | 11 | 0.88723 | 580.48 | 9.62 × 10⁻⁸ |

The tests perturb the preload and gauge in separate complete searches.
A second comparison varies all six dimensions of an inward orthogrid
under external pressure with a held temperature change. A third test
checks the derivative of modal work on a twisted joint against perturbed
Fourier matrices.

### Why the mode can stay fixed in this derivative

At a simple zero of the [Hermitian tangent](stability.md), define
\(W=v^*H_n v\) for the mode \(v\). Both terms containing \(dv\)
vanish because \(H_n v=0\). Let \(R=0\) be the order-zero equilibrium,
including preload. Differentiate along that branch.

\[
K_0^T z=W_q^T,\quad
\bar W_x=W_x-z^T R_x,\qquad
\frac{d\lambda}{dx}=-\frac{\bar W_x}{\bar W_\lambda}.
\]

Tensyl sums the work of the real and imaginary parts of the mode.
For either part let \(y\) be the element field, \(v\) its first
variation in the mode and \(a\) its second variation from the common
tangent plane at a joint. The chain rule gives

\[
 W = \sum_{\rm phases}\int
   \bigl(v^T H(y)v+g(y)^T a\bigr)\,\mathrm{d}A,
\]

where \(g,H\) are the [force and stiffness per unit area](../theory/shell-energy.md).
Hold the nodal mode fixed as the equilibrium and section change. Tensyl
differentiates this work with a complex step of \(10^{-30}\) in each
displacement, section stiffness entry, thermal load and pressure input.
The imaginary part divided by the step gives the derivative. Use the
ordinary transpose in this calculation. Conjugation would reverse the
sign of a first-order term. Only symmetric changes of the section
stiffness have a mechanical interpretation.

Tensyl interpolates
the zero of signed work in the bracket, solves equilibrium there and
uses the upper witness. `slopes.factor` is that interpolated coordinate.
`check.factor` remains the bracket midpoint. Tighten the bracket to
check the effect of the finite witness error.

`slope` is the total work derivative along the path. `slope_error`
compares it with the bracket secant. `separation` compares the second
eigenvalue of the diagonally scaled upper tangent in this order with
the first mode's work change across the bracket in the same coordinates.
`residual` checks the order-zero adjoint solve. The implementation
requires one reported nonzero order, regular order-zero equilibrium,
a separation greater than one bracket work change and a descending
slope within 1% of the secant. These numerical checks detect unresolved
crossings. They do not exclude nearby competing orders outside the
bracket or establish physical applicability. Repeat the search after
a design step. Use a separate study for mode switches, limit points or
loss of stability about a nonaxisymmetric equilibrium.

## Change radius at fixed volume

Increasing the tank radius shortens the barrel at fixed internal volume.
With 150 stringers and 30 ring pitches the two pitches change in opposite
directions. The pressure also acts over a different area. Express those
relations in a drawing function so all four effects enter the same
derivative.

```python
--8<-- "docs/examples/scripts/shape.py"
```

At the nominal 1.5 m radius, a 1 mm increase predicts a 0.197 kg mass
reduction, a 26.2 kPa increase in the nominal stringer tip stress and a
0.000976 increase in the ideal external pressure multiplier. These are
local slopes under the stated loads. A different wave can govern after a
finite step. The pitch and mode checks still apply.

`DesignVariable` prepares `model`, `minus` and `plus` once at \(x\) and
\(x\pm h\). The mass includes any replacement lands. `mass_gradient`
is absent (`None`) for missing density. `volume_gradient` uses the
initial [pressure surface](equilibrium.md), including its offset.
In this example the gradient vanishes by construction. The shell
datum encloses the specified volume. Displaced volume from the ribs
is excluded.

Use the variable directly or combine several directions with the built-in
parameter names. The nominal drawings must agree. At the *same* free
coordinates the solver centers differences of the residual, each
probe reading and, for a critical factor, the work of the same mode.
The nominal tangent then gives redistribution as above. This costs two
residual evaluations per custom direction without tracing a Newton solve
or repeating a critical search. Loads stay fixed in their specified
form. For instance a fixed ring moment has a changing lever arm. A
probe stays at the same part fraction and azimuth, so it can move in
space. A change that carries a land boundary across it is rejected.

### Check both step and mesh

The table compares the order-five factor derivative per metre at two
partial-difference steps with two full neighboring searches separated
by 0.4 mm. The latter interpolate the crossing from signed modal work
with a relative bracket of \(2\times10^{-6}\). The study used orders
0 through 99. At 320 elements one perturbed search with a tighter
\(10^{-7}\) bracket could no longer establish both signs of work.
Keep the resolved bracket and check its width against the response
change.

| Elements | \(h=10\) µm | \(h=5\) µm | Independent searches |
|---:|---:|---:|---:|
| 80 | 0.976321 | 0.976321 | 0.976321 |
| 160 | 0.976321 | 0.976320 | 0.976321 |
| 320 | 0.976321 | 0.976321 | 0.976329 |

Use a smooth drawing function and a step in its input units. Check
step size again after refining the mesh. The 320-element result at
\(h=100\) µm was 0.976431. Keep part and member identities,
supports, element layout, orders and quadrature fixed. Sweep integer
counts, gauge lists and changes of topology separately. The solver
cannot detect arbitrary discontinuities inside the drawing function.

## Stage dimensions and pad laws

Read `stage.dimensions` for the available names. A band has entries such
as `lower.weld.width` and `lower.weld.thickness`. An attachment on the
skirt end at the mount has `attachments.mount.skirt.end.axial` when the
axial law has a positive independent stiffness. Pad extent and clocking
remain adjustable with either an independent or a matrix law.
Use `stage.resize(changes)` to build another drawing on the same mesh.
The mass gradient subtracts the displaced acreage and assigns zero mass
to the spring law.

Call `state.linearize(probes, wrt=names)` on a stage for stationary probes.
Tensyl centers differences of the assembled work at fixed motion, then
solves all derivative right-hand sides with the same constrained tangent
factorization. The relative increment defaults to 0.00001. For a zero
angle use that increment in radians. For a zero section offset the reference
scale is 0.001 times the largest radius. The result splits the effect at
fixed motion from elastic redistribution.

Keep the harmonic list fixed for the derivative and verify both neighboring
drawings with independent solves. A probe crossing an edge, a change in
connectivity or an unresolved automatic solve invalidates the derivative.
Use the full installed model for these queries. The default `method="auto"`
chooses an adjoint solve when the number of probes is at most the number
of variables. Otherwise it uses a direct solve. To check the two, request
`method="direct"` and `method="adjoint"` on the same solution. The adjoint
uses the **transpose** of the constrained tangent. An open face under
follower pressure can make this distinction measurable. See
[pressure work](../theory/branched-shells.md).

You can vary an independent spring coefficient. A coupled matrix entry,
a critical mode and a discrete count have no stage derivative here.

For explicit rings the same call also accepts `load.0.scale` for the
dimensionless multiplier on the first resolved action, `delta_temperature`
when thermal properties are available, and `cavities.a.pressure` for the
prescribed base pressure in cavity `a`. The pressure gradient stays fixed.
For one prescribed cavity, `pressure` varies its differential at fixed
ambient pressure. A partial fill or tabulated pressure profile has
no independent base-pressure variable here. Check `state.loads` for
the resolved order of actions before selecting a multiplier.
