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
in `thermal`. Unknown mass or expansion gives `None`. For the sheet,
\(A\) scales with gauge and \(D\) with its cube. For orthogrids the
solver evaluates the analytic strip expressions with independent
[complex steps](https://epubs.siam.org/doi/10.1137/S003614459631241X)
and compares the results with centered differences of rebuilt general
energy sections in tests. The reference stays at the skin midplane.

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
Use `wrt` to set the column order. `pressure`, `axial_force`, `extension`
and `delta_temperature` are available when the restraints, temperature
data and closure admit them. In a coupled solve, `load.0.scale` is a
dimensionless multiplier of the first action in `state.loads`, evaluated
at one. This scales its signed components together and holds the other
loads fixed. All derivatives hold the meridian, mesh, supports, angles,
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

The symmetric tangent allows the same band factorization for every
right hand side. With `method="direct"` solve \(Kq_x=-R_x\) and use
\(J_x+J_q q_x\). With `method="adjoint"` solve for the multipliers
instead. The default chooses the smaller number of right hand sides.
`residual` gives the worst relative infinity-norm residual of the
linear systems. This measures numerical balance, not conditioning.

The result is a derivative on the current regular equilibrium branch.
Recheck near buckling, where the tangent can become singular. A fixed
probe does not differentiate a maximum across interchangeable stations
or cases. At zero equivalent stress use a signed component. The von
Mises norm has no unique gradient there.
