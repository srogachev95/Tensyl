# Trace a pressure or compression limit

A shallow dome can continue to deflect as the pressure needed to hold it
falls. A solve at fixed pressure can then stall or jump to a different
shape. Use `trace` to follow the connected nonlinear equilibria, including
a decreasing-load segment. Test for nonsymmetric buckling as well. The
structure may already be unstable before the first pressure maximum.

## An externally pressurized cap

The cap has a spherical radius of 1 m, half angle 0.16 rad and thickness
2 mm. Its circular edge is clamped. Pressure is negative on the exterior.
Use `caps=True` to close the pressure volume at the circular cut.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(70e9, 0.3)
cap = ts.Shell(surface=ts.SphericalCap(1.0, half_angle_rad=0.16),
               section=ts.prepare(ts.Skin(thickness=0.002, material=metal)),
               elements=32)
model = ts.Assembly({"cap": cap}).prepare(end=ts.Edge.clamped())
load = ts.Case(name="outside", pressure=-336000, caps=True)

path = model.trace(load, step=0.06, steps=100,
                   displacement_scale=0.001, stop_after_turns=2)
print(path.status, len(path.points), path.rejected)
history = path.table({"pole": ts.Probe("cap", "axial", u=0.0)})
for turn in path.turns:
    state = turn.solution()
    print(-state.case.pressure, state.at("cap", u=0.0).axial)
```

Run `uv run --extra solver python docs/examples/scripts/cap.py` for
the complete example. The load factor increases initially. At a turning
point its derivative `load_rate` changes sign. Each refined turn is
available separately from the accepted predictors in `path.points`.
`point.solution()` rebuilds the tangent and reactions at that point,
including any fixed preload. It keeps the displacement on the traced
branch even where other equilibria exist at the same pressure.

| Elements | Maximum step | First pressure maximum (Pa) | Following minimum (Pa) |
|---:|---:|---:|---:|
| 16 | 0.060 | 343602.67 | 304247.81 |
| 32 | 0.060 | 343577.69 | 304227.55 |
| 64 | 0.060 | 343576.12 | 304226.28 |
| 64 | 0.025 | 343576.12 | 304226.28 |
| 96 | 0.025 | 343576.04 | 304226.21 |

The inward pole motions at the two extrema are 0.6921 and 1.9774 mm.
The [Fourier stability test](stability.md) finds an earlier order-two
instability between **258,617 and 258,621 Pa** on the last four meshes.
The first maximum would overstate the observed onset by about 33%.
The cylinder and dome examples use linear elastic materials and ideal
geometry. No imperfection or material knockdown is included.

## Choose the path controls

`preload` stays fixed as the factor multiplies the increment. All
[cut and joint restraints](assembly.md) stay fixed, including planar
caps. On a coupled Fourier model use `preload_loads` for fixed ring
actions and `loads` for proportional ring actions. Load direction,
thermal resultants, the two sides of a joint and any prescribed change
in end displacement enter the derivative of the residual. Dead actions
have a fixed direction. Pressure follows the surface normal.

The path coordinate combines load factor and RMS free nodal translation.
`step` is the maximum dimensionless predictor length. `steps` limits
the number of accepted steps after the preload. Choose a positive
`displacement_scale` in the model's length units to control how strongly
translation counts. By default it is the RMS of the initial unit-load
tangent, floored at the square root of machine precision times the model
length scale. Hold it fixed when comparing step sizes. Fourier sine and
cosine coefficients have weight one half. Slopes remain in the equilibrium
equations and carry no independent weight in the step length.

`step_limit` means the requested number of steps was taken. `turn_limit`
means the requested number of extrema was found. `step_too_small` keeps
the last accepted point and all failed predictors in `rejected`. A failed
predictor cannot establish a physical limit. Halve the step and check the
mesh, pole behavior and curvature of the path. A coarse step can skip a
pair of extrema. An equilibrium on an unstable segment is a mathematical
solution. This procedure does not predict the dynamics of snap-through,
switch branches at bifurcations or validate large material strains.

## How the corrector crosses a fold

Use the tangent-plane condition of
[Dickson, Kelley, Ipsen and Kevrekidis, equations 2.1–2.4](https://arxiv.org/pdf/math/0603716#page=4),
with the translation and load weights above. For \(x=(q,\lambda)\),
the previous unit tangent \(t\), weight matrix \(W\), and predicted point
\(x_p=x_0+\Delta s\,t\), Newton corrections solve

\[
\begin{bmatrix}K&R_\lambda\\ t_q^T W_q&t_\lambda\end{bmatrix}
\Delta x =
-\begin{bmatrix}R\\t^T W(x-x_p)\end{bmatrix}.
\]

Use the existing meridional band with two right sides and eliminate the
single load unknown. If the structural band is singular, or the two
particular solutions cancel by more than five decimal orders, pivot the
whole bordered system with sparse LU. The next tangent satisfies the
same equations with a zero force right side and a unit last entry, then
is normalized. Near a simple fold the structural tangent can be singular
while the augmented one remains regular.

A correction farther than half the predictor length or a tangent cosine
below 0.7 triggers a shorter step. These are numerical safeguards.
Tensyl halves a rejected step down to `min_step`, by default `step/2048`,
and grows a step completed in at most four iterations by up to 35%.
On a sign change, solve for zero load rate with a bracketed scalar root
on that step. Check convergence by changing the maximum step and mesh.

## Find the first observed loss on the traced branch

```python
axis = path.buckling(orders=[0])
loss = path.buckling(orders=range(31))
print(axis.status, axis.factor, axis.order, axis.turn)
print(loss.status, loss.factor, loss.order, loss.turn)
print(loss.work)
```

On the 32-element cap, restricting the search to order zero gives a
turn at factor 1.02255. Including all orders through 30 gives order
two near 0.76970, with no turn in the final bracket. Reduce the half
angle to 0.13 rad on the same drawing and the first detected loss in
this order range occurs at the pressure maximum, near factor 0.67333.

`before` and `after` are points in **path order**. The calculation tests
every accepted equilibrium up to the first detected loss, then bisects
the distance on the previous tangent plane. The target width is `rtol`
times the local absolute load factor. If the load rate changes sign in
the final interval, `turn` holds the corrected extremum and `factor` uses
its load. Otherwise the reported factor averages the two sampled loads.
Read `work` for the signed trial work at the endpoints. A unit-peak mode
has arbitrary scale, so compare the signs within each pair.

For a coupled trace, request all equilibrium orders plus the desired
perturbations. `order` then denotes the dominant energy contribution.
`equilibrium_tolerance` applies to imbalance on the perturbation space.
As with a [load-controlled search](coupled.md), test additional orders
and a finer path. A loss between positive samples can be missed.
`no_loss_sampled` describes the tested path only. A path cut short by
failed correctors with no earlier crossing returns `incomplete_path`.
Both outcomes have no reported multiplier.

## What a static crossing establishes

On a stage with a nonsymmetric follower-load tangent, two singular
directions can pass through zero together without changing determinant
sign. For constrained blocks up to 256 coordinates, the stage search
also examines real singularities along the straight line between
successive sampled tangents. It checks both left and right null vectors
of that interpolated matrix. A candidate calls for smaller load steps.
An unresolved repeated root stops the search. The record
`static_candidates` describes the interpolated check, which does not
establish a singularity on the actual equilibrium curve. Larger
nonsymmetric blocks still use determinant orientation. In either case
the result concerns sampled static divergence. A dynamic instability
can occur without any static singularity.

For a linear admissible map \(q=T y\), restart recovers the least-squares
coordinates \(y\) from the physical displacement. The virtual work
residual remains \(T^*r\). This matters when several restrictions share
a coordinate. Dividing each projected displacement by its column's
squared norm only works when the columns are orthogonal.
