# Follow an elastic buckling path

An axisymmetric pressure field can buckle a vessel into many circumferential
waves. The shape under load and the disturbance that first lowers the
energy need different angular resolution. Use a [prepared vessel](equilibrium.md)
to test specific orders, including zero for axisymmetric perturbations.

```python
# Continue the tank example with a uniform external pressure increment.
external = ts.Case(name="external", pressure=-10_000)
scan = model.buckling(external, orders=range(121), intervals=8)
print(scan.status, scan.lower, scan.upper)
for candidate in scan.modes:
    print(candidate.order, candidate.residual)
    nodal_motion = candidate.at(theta=[0.0, 0.5, 1.0])
```

`model.buckling` applies `preload + factor * increment`. Keep a tank
pressure constant during an axial test by putting it in the preload.
Use the [sealed cut cylinder](equilibrium.md#how-the-ends-are-loaded)
for a compression test. A load pair requires two circular cuts.

```python
pressure = ts.Case(name="pressurized", pressure=40_000, caps=True)
compression = ts.Case(name="axial", axial_force=-1_500_000)
test_result = test.buckling(
    compression, preload=pressure, orders=range(101), max_factor=2,
)
```

The same closure applies along the path. A cap keeps each end planar,
so a nonzero Fourier order cannot warp it axially. Specify radial and
circumferential restraints independently. Leaving an end free to slide
circumferentially can admit a very different low-order mode. Pinning the
radius alone does not fix the tangential displacement.

## Choose two tolerances

`tolerance` sets the relative force and displacement correction tests at
each equilibrium. It defaults to \(10^{-10}\) on a buckling path. `rtol`
sets the requested relative width of the load bracket and defaults to
\(10^{-4}\). The [coupled search](coupled.md) also has a separate
`equilibrium_tolerance` for imbalance in the wider perturbation space.

On a tightly graded mesh the smallest element can set the attainable
force balance. Bending forces from neighboring displacements can be much
larger than their difference. If a solve stalls despite tiny corrections,
inspect the shortest elements and the reported rounding scale. Compare
a less aggressive grading and multiple equilibrium tolerances on a mesh
where both converge. No tolerance changes automatically.

For an axisymmetric path, `result.solve_residuals` parallels
`result.samples`. For a coupled path each sample has a `solve_residual`.
Both expose `max_residual` over the accepted solves and keep `rejected`
steps separately.

## Check for a change of governing order

Two different orders can lose stiffness at nearly the same increment.
A stress or gauge change can reverse their order. The first bracket
alone can hide a shorter wave that the grid cannot resolve.

```python
if scan.upper is not None and scan.order not in (None, 0):
    for other in scan.competitors(relative_gap=0.025, intervals=4, rtol=1e-5):
        print(other.lower, other.upper)
        for mode in other.modes:
            print(mode.order, mode.resolution())
```

Start from an axisymmetric equilibrium search that includes order zero.
The original bracket retains its ties. Continue along the same symmetric
branch from its upper factor to 1.025 times that value. This explicitly
extends the requested load range, even if the first crossing was near
`max_factor`. At each step test all remaining orders together, bracket
the next sampled loss and remove those orders. The returned tuple holds
only additional crossings. Each bracket records the orders still under
test, the original preload and increment, the actual samples, residuals
and signed mode work. An empty tuple means no additional crossing was
found in the specified window. Refine the number of intervals to check
for missed losses. Order zero must remain regular or the search stops
with an error.

These are alternative instabilities of the symmetric branch. The actual
structure could leave it at the first loss. The search cannot find a
second shape at an order already removed. For a single order,
[critical gradients](sensitivity.md) also test eigenvalue separation
within that order. Recheck the whole spectrum at a new design.

## Read the evidence

- `solution.stability(orders=...)` tests one nonlinear state. A returned
  nonpositive order failed a banded Cholesky factorization. A pivot close
  to zero merits a refined check.
- `scan.lower` has a positive definite tangent at all requested orders.
  `scan.upper` has at least one nonpositive direction. `scan.factor` is their midpoint. The reported order
  is empty if several orders compete inside the final bracket.
- `scan.samples` records the tested factors and nonpositive orders in
  evaluation order. `scan.rejected` records trial equilibria that failed.
  Each such failure triggers a smaller step. If equilibrium remains
  unresolved, the search raises `ConvergenceError`.
- A `no_loss_sampled` outcome has no upper bound and no factor. Increase
  the load range or resolution as appropriate. A load grid can miss a
  narrow crossing and an order cutoff can exclude the actual mode.
- Each reported mode has positive work at the lower state and negative
  work at the upper state. The mode has unit maximum nodal displacement
  component and arbitrary phase. The small residual measures an eigenpair
  of the diagonally scaled tangent at the upper load.

With closely spaced elements the largest scaled stiffness may belong to
a region that barely moves in the mode. The first sign test uses a floor
of 64 times floating-point epsilon times the maximum absolute row sum
of the scaled upper tangent. If the work has the correct signs but one
magnitude is below this floor, Tensyl independently evaluates the two
real phase variations of the potential at the integration points.
`mode.element_work` then records both signed results. Each must exceed
64 times epsilon times the sum of absolute contributions in magnitude,
with the expected sign, and the band and integration results must agree
within 5% of the latter. These numerical safeguards reject ambiguous
signs. They set no engineering tolerance on the load.

A bisection endpoint can happen to fall directly on the zero of work.
For an axisymmetric base state the search then tries once to center the
crossing inside the requested tolerance. `scan.unresolved_bracket` records
the original pair. After three extra bisections, Tensyl places two new
endpoints on either side of the smaller interval, within the original
load range. It solves both equilibria and repeats **all** order and
work tests. The returned pair still satisfies `rtol`. The full evaluation
history can include samples inside the final bracket. An ambiguous sign
after this retry raises an arithmetic error.

The result is an ideal elastic stability calculation along the followed
equilibrium branch. Check material strain, imperfections, load control,
discretization and applicability independently. For simple turning points, use [continuation](continuation.md).
Apply empirical design factors outside the solver.

Check [the number of grid bays in a half wave](resolution.md) with
`candidate.resolution()`. The same check works with the coupled stability
result. A well-resolved eigenpair can represent a wave too short for the
smeared wall.

## Why a broad search is inexpensive

Use the [same energy](../theory/shell-energy.md) as the equilibrium
calculation. A complex amplitude multiplying \(\exp(i n\theta)\) retains
both Fourier phases. Angular differentiation multiplies it by \(i n\).
The map to displacement and its first and second derivatives therefore
has the form \(F_0+i n F_1-n^2 F_2\). Sandwiching the real physical
energy Hessian between this map and its conjugate transpose gives

\[
H(n)=H_0+i n H_1+n^2 H_2+i n^3 H_3+n^4 H_4 .
\]

These five real bands describe the physical elements. At a twisted
[joint](../theory/shell-energy.md#tangent-plane-at-a-change-of-section)
the slope variation can also contain a first angular derivative.
Applying that map on both sides adds terms \(i n^5 H_5+n^6 H_6\).
Compute the bands once per equilibrium. Order zero is also
assembled independently in the Newton solve. Tests compare the two and
check a twisting laminate against centered variations integrated over
real angles. Rotational invariance of the *loaded tangent* is essential
for separate order checks. Circumferentially varying loads, lands or
prestress can invalidate that separation.

For each pole the Cartesian transverse components have orders \(n-1\)
and \(n+1\). Regularity retains a transverse value at order one and
a transverse first derivative at order two. Higher orders vanish with
their first derivatives. Remove remaining rigid translations and rotations
before checking definiteness. The azimuthal sine and cosine pair describes
one family on an axisymmetric structure. The solver returns one negative
direction per failing order.

## Numerical checks

For a perfect sphere with radius 165 in, thickness 0.2 in, E of 10.6
million psi and Poisson ratio 0.33, the thin-shell reference is
\(2E(t/R)^2/\sqrt{3(1-\nu^2)}=19.0504\) psi. The 64-element external
pressure test gives about 19.04 psi among orders 45 through 55.
[Classical sphere formula](https://ntrs.nasa.gov/api/citations/19680014323/downloads/19680014323.pdf#page=113)

For a 1 m long cylinder with radius 0.5 m, thickness 3 mm, E of 70 GPa and
zero Poisson ratio, restrain radial and circumferential displacement at both
ends and keep planar ends. The order 12 instability under compression is
about 98.9% of the classical long-cylinder force
\(2\pi E t^2/\sqrt{3(1-\nu^2)}\). The finite ends and updated geometry
make this a limiting comparison. [NASA SP-8007, section 4.1](https://ntrs.nasa.gov/citations/20205011530)

Run `uv run --extra solver python benchmarks/buckling.py` for the joined
vessel. Add a 140 in barrel between two 82.5 in deep ellipsoidal heads,
using the sphere's radius, thickness and material. Each trial starts
from zero and scans orders 0 through 160 on the perfect shell.

| Elements per head | Barrel elements | Internal pressure bracket (psi) | External pressure magnitude bracket (psi) |
|---:|---:|---:|---:|
| 48 | 74 | 46.7997–46.8018 | 0.56756–0.56759 |
| 96 | 148 | 46.7997–46.8018 | 0.56756–0.56759 |
| 144 | 222 | 46.7997–46.8018 | 0.56756–0.56759 |

The three meshes agree at the resolution of the search. Internal pressure
selects order 87. External pressure selects order 15. These are numerical
checks for a homogeneous wall. A grid, a different barrel length or an
actual end fixture changes the problem.

## When can the sign check use a real matrix?

For a reflection-symmetric equilibrium, a quarter-period phase shift of
the two azimuthal degrees of freedom can make the harmonic operator real.
At an ordinary node set \(P=\mathrm{diag}(1,1,1,1,i,i)\). At a joint apply the same phase to every azimuthal coordinate, including both slopes. The work of \(Pv\)
in \(H\) equals the work of \(v\) in \(P^* H P\) because the change of
basis is unitary. A real symmetric transformed matrix has the same
definiteness over real and complex vectors.

Before scanning, Tensyl checks all polynomial coefficients. Even
powers must couple coordinates with the same phase. Odd powers must
couple opposite phases. A nonzero incompatible entry of any magnitude
keeps the complex path. Complex pole constraints, mode recovery and
signed work checks continue to use the full Hermitian band. Both
circumferential phases remain available in every search.

For a resolved nonzero-order crossing, [differentiate the load factor](sensitivity.md#critical-load-on-a-single-mode-branch) with respect to a drawing dimension, preload or load increment.

## Compare with a linear buckling prediction

When reproducing a linear eigenvalue study, freeze the stresses from
a linear solution and use the undeformed shell as the reference. For
the same sealed cut cylinder used above,

```python
reference = test.solve(ts.Case(name="axial", caps=True, axial_force=-1_500_000),
                       geometry="linear")
prediction = reference.linear_buckling(orders=range(61))
print(prediction.status, prediction.factor, prediction.dominant_order)
print(prediction.residual, prediction.equilibrium_residual)
```

Supply order zero and all harmonics used for equilibrium. This also works
on a [coupled solution](coupled.md) with ring loads and [lands](lands.md).
Every action in the case scales with the factor, including temperature
change, imposed extension and pressure. A fixed pressure during increasing
compression requires the updated path at the top of this page.

Use the [differential stiffness convention](https://docs.software.vt.edu/abaqusv2025/English/SIMAPDFResources/THEORY.pdf#page=85)
with an unstressed base. Let \(S=C\eta'_0 q-S_\mathrm{thermal}\) be the
linear resultants. For the [Tensyl strain and volume measures](../theory/shell-energy.md)
the two quadratic forms are

\[
v^TKv=\int (\delta\eta_0)^T C\,\delta\eta_0\,dA,\qquad
v^TGv=\int S^T\delta^2\eta_0\,dA-p\,\delta^2 V_0 .
\]

Both variations include joint compatibility. \(S\) includes moments.
Dead ring forces enter through \(S\). Only the pressure potential has
a load Hessian. Keeping the material term at zero displacement omits
the effect of changing geometry on the elastic stiffness. In particular,
this pencil need not agree with the updated calculation even at small
material strains.

Solve \(-Gv=\mu Kv\). The largest positive \(\mu\) gives the lowest
positive multiplier \(1/\mu\). After applying the unloaded acreage
Cholesky factors the elastic operator is the identity on a uniform
circumference. With lands, keep the stiffness difference in \(K\).
`energy_fractions` uses the uniform acreage metric to distinguish orders
even when the land couples them. The relative mode shape, `at(theta)` and
`resolution()` follow the coupled stability convention.

Two close modes can exchange places when you change the land thickness.
For each [sector phase](coupled.md#separate-the-sector-phases) Tensyl
solves \(Gv=\theta Kv\) for the **smallest** \(\theta=-\mu\).
If \(G-sK=LL^T\), every admissible Rayleigh quotient exceeds \(s\).
The largest eigenvalue of \(L^{-1} K L^{-T}\) is then
\(1/(\theta-s)\). After the [Lanczos search](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html),
Tensyl checks the original equations and factors again just below the
candidate. A failed factorization sends the search lower. The smallest
successful check shift over all families is `bound`. It bounds
\(-\mu\) on this mesh and trial space, at working precision.

When the two bands and a factor would exceed 1 GiB, Tensyl switches to
matrix-free Lanczos with an iterative elastic solve. That search and the
uniform-wall iteration leave `bound` unset.

For a resolved direct prediction, `factor_interval` returns
\((-1/\mathrm{bound},1/\mu)\), in load multipliers. The first number
comes from the successful shifts. The second is the Rayleigh quotient
of an admissible mode. The interval covers the first loss in the
searched space at working precision. It says nothing about an omitted
order, a finer meridian or an error in the preload. Without both a
prediction and a lower bound the interval is `None`.

Read `families` to audit the direct search. Each entry gives the phase,
the Rayleigh value \(\theta\), the successful shift below it, the
residual and the counts of factorizations and operator products.
`coordinates` counts free real unknowns in that solve. On the
[mirror-symmetric cylinder](../validation/wavelet-lands.md#when-a-reflection-supplies-the-other-real-mode),
`paired` records whether one computed parity supplies both real modes.
An empty tuple means this search supplied no individual phase records.

The residual divides \(\|-Gv-\mu Kv\|\) in acreage coordinates by the
larger action norm or a reference scale times \(\|v\|\), whichever is
greatest. The direct search uses the largest absolute diagonal quotient
or mode value over the families. The iteration estimates its scale with
four power steps. The sign test requires the magnitude of
\(\mu Kv\) to exceed ten residual norms and \(10^{-12}\) of that scale.
A poorly resolved sign, a nonpositive leading reciprocal or a wider-space
imbalance above `equilibrium_tolerance` withholds the factor. An
unconverged mode raises an error. A repeated or nearby eigenvalue can
change the shape substantially. Check an independent range of trial orders
and mesh sizes. The [STAGS comparison](../validation/orthogrid-cylinders.md)
illustrates the distinction between a prediction and a design limit.

## Sandwich shells

The solver omits transverse shear, so a flexible core makes the reported
sandwich buckling load high. Check [the shear ratios](resolution.md#check-the-shear-stiffness)
for each participating part. A ratio of 0.05 corresponds to about 2.5%
loss for the [axisymmetric cylinder estimate](../theory/shell-energy.md#transverse-shear-and-buckling).
If the mode needs shear flexibility, check the load with a model that
includes it before sizing the faces.
