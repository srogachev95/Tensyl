# How much does bending ovalize the barrel?

A moment at the open end of a round tube puts one side in tension and the
other in compression. The applied force varies once around the circumference.
At finite deflection that same load also flattens the section. To see the
flattening, retain at least order two in the displacement field. To see
whether the stress has settled, add further orders and refine the meridian.

Run `uv run --extra solver python docs/examples/scripts/bending.py`.

```python
--8<-- "docs/examples/scripts/bending.py"
```

The maximum midspan compression is about 245 kN/m. The radial component of
order two at the free end has an amplitude of 2.26 mm. The 41 stations and
72 angles in the query are output locations. Changing them does not change
the numerical solution.

## Use a physical load and a physical restraint

Start with the same [shell and restraints](equilibrium.md) you would
use for uniform pressure. Add `.fourier(orders=...)` to that prepared
model. Include zero. Tensyl supplies a cosine and sine for every positive
order. Give the solve a `Case` for the axisymmetric actions and use
`loads` for any combination of the following reference loads.

| Load | Physical meaning |
|---|---|
| `BendingMoment(moment=M, angle=β)` | An axial force per radian \(M\cos(\theta-\beta)/(\pi R)\) at the cut. Positive axial force peaks at β for positive M. |
| `LateralForce(force=F, angle=β)` | Total force F uniformly distributed at a fixed spatial angle β in the transverse plane. |
| `Torque(torque=T)` | A tangential force per radian \(T/(2\pi R)\) toward increasing azimuth. |
| `RingLoad(order=n, cosine=c, sine=s)` | \(c\cos(n\theta)+s\sin(n\theta)\) in axial, radial and positive azimuthal components, force per reference radian. |

Angles are in radians. The default location is `at="end"`. Select
`at="start"` for the other cut or `at=ts.Joint("aft", "barrel")` for
the common circle of two adjacent parts. Loads are fixed in the reference frame.
A pole cannot carry a ring load. The transverse force and bending moment
require supports against lateral rigid motion and tilt. A torque needs
a circumferential restraint. `caps=True` keeps the cut ends in planes
normal to the reference axis for pressure work. An imposed axial force
wave cannot do work there. Use a lateral force, or model an actual closure
and introduce the load at an interior joint.

Use `initial=tube.solve(pressure_case)` to start from a pressure equilibrium
on the same preparation. Supply the full target case and all target loads.
With `steps` and no initial state the loads scale together from zero.
`geometry="linear"` uses the tangent at the unloaded reference.

## Apply a load between the ends

An engine mount or a test fixture often meets the shell away from an
end. Give each change of section a part name. Use the same joint for
an action or support under mesh refinement. Only restrained coordinates
carry support reactions. These are ideal continuous ring restraints.
The model does not infer the stiffness or dimensions of a frame.

```python
import tensyl as ts

law = ts.prepare(ts.Skin(
    thickness=0.006, material=ts.IsotropicMaterial(E=70e9, nu=0.3)
))
tank = ts.Assembly({
    "aft": ts.Shell(surface=ts.EllipsoidalHead(
        radius=1.2, depth=1.2, end="start"), section=law, elements=8),
    "barrel": ts.Shell(surface=ts.Cylinder(1.2, 3), section=law, elements=12),
    "front": ts.Shell(surface=ts.EllipsoidalHead(
        radius=1.2, depth=1.2, end="end"), section=law, elements=8),
})
mount, transfer = tank.joints
supported = tank.prepare(supports={mount: ts.Edge.clamped()})
model = supported.fourier(orders=range(3))
result = model.solve(
    ts.Case(name="line"),
    loads=[ts.LateralForce(at=transfer, force=20000),
           ts.BendingMoment(at=transfer, moment=75000),
           ts.Torque(at=transfer, torque=2400)],
    geometry="linear",
)
r = result.support_reactions[mount]
print(r.radial[1] - r.circumferential[2])
print(1.2 * r.axial[1] - r.rotation[1])
print(1.2 * r.circumferential[0])
```

Expect −20,000 N transverse, 20,000 × 3 − 75,000 = −15,000 N·m bending
and −2,400 N·m torque. These identities follow from rigid translation
and rotation of the reference cylinder in the linear model. The axial
arm and the normal rotation both enter moment balance. In a nonlinear
solve use the current geometry and the work conjugate to the
[joint rotation parameter](../theory/shell-energy.md#tangent-plane-at-a-change-of-section).
A support on a joint constrains the same degrees of freedom in
equilibrium, buckling, refinement and population studies. An order-zero
solution returns a scalar in each field of `support_reactions[mount]`.

## Read a station or an entire surface

`result.at("barrel", u=..., theta=...)` broadcasts fractions and angles.
Use one column of fractions and one row of angles for a rectangular grid.
The resulting `ShellState` retains both coordinates and supports section
recovery. For instance, on an orthogrid, `state[20, 36].recover()`
returns the rib loads at midspan and angle π. Strains and stresses
follow the wall frame, whose second axis points against increasing theta.
Exact poles have no unique meridional basis. Query a nearby station for
coupled strains.

`result.amplitude(n)` gives complex nodal displacements in axial, radial
and positive azimuthal order. The physical contribution is
\(\mathrm{Re}(q_n e^{in\theta})\). `result.reactions` gives generalized
support actions with axes cut, nodal component and real wave. Nodal
components are axial displacement, tangent slope, radial displacement,
normal slope, azimuthal displacement and azimuthal slope. Real waves run
\(1,\cos(n\theta),\sin(n\theta),\ldots\) in ascending order. The entries
are integrated against each wave. In the example, axial reaction times
radius less the normal slope reaction, both in the cosine of order one,
balances the applied moment.

## Which harmonics interact?

The weak form follows the [same metric, change of curvature and volume
potential](equilibrium.md) as the axisymmetric solver. The displacement and
its two angular derivatives are evaluated in physical angle before computing
the strains. Integrate the residual and the second variation against the
retained waves. Newton's method updates all amplitudes together. For
a nonuniform equilibrium even a uniform wall can couple orders. The
positive-definiteness check on the returned tangent covers **only this
retained space**. A bending calculation through order four can miss a
short-wave instability.

If the orders have a common divisor \(d\), the assumed response repeats
\(d\) times. Tensyl integrates a sector of angle \(2\pi/d\). For example,
`orders=[0, 2, 4]` imposes two identical halves. That choice excludes
antisymmetric responses. It does not resolve individual ribs. The default
number of samples per sector is \(4n_{\max}/d+1\), enough for the quartic
membrane energy. The normalized director in bending makes its energy
nonpolynomial. Increase `angles` to check angular integration.

The implementation differentiates the energy in the physical field,
then integrates pairs of angular derivatives into the meridian band.
The cost and memory grow with the number of retained orders. Reserve
this direct coupled solve for a small set of important harmonics.
Use the [independent order scan](stability.md) for high-order buckling
about an axisymmetric equilibrium.

## Add harmonics where the force balance needs them

A plausible stress can settle before the shell has found equilibrium
in a wider angular space. Start with enough orders to represent the
applied loads. Set the highest order you are willing to **solve** with
`through`. Ask the solver to check additional orders beyond that limit.

```python
--8<-- "docs/examples/scripts/enrich.py"
```

In this example the minimum axial stress changes by just over 500 Pa
out of about 26.5 MPa when adding orders four and five. The displacements
and stresses already satisfy the default relative change test. Yet the
wider residual is \(2.17\times10^{-4}\). Adding six and seven brings
it down to \(1.95\times10^{-6}\). The stress and displacement then
match a separate solve retaining orders zero to twelve within one part
per million **on this same meridian and sampling grid**.

`check.solution` is the last successful equilibrium. `history` records
which orders entered each step. `responses` includes signed changes and
the actual station, angle, side and fiber, including for a moving peak.
`spectrum` gives the final [force residual and elastic work per order](lands.md#identify-the-missing-harmonics).

The search preserves the initial sector. With ten equal sectors and
`through=80, guard=3`, test all multiples of ten through 110. Only
orders up to 80 may enter the solve. Add the order with the largest
free equation imbalance first. Fill the rest of each batch of `add`
orders by largest elastic correction energy. The nonlinear solver
starts from the previous amplitudes with both phases of new orders
set to zero. Integration points for the wider check stay fixed.

`balanced` requires the wider residual to meet `equilibrium_tolerance`
and every requested reading to change by at most
`atol[name] + rtol * max(abs(new), abs(old))`. Supply absolute
tolerances in the units of each reading near zero. Requested readings
need at least two levels for comparison. A sharp [land](lands.md)
can exhaust the permitted orders before force balance. Inspect
`order_limit`, `step_limit` or `solve_failed` and any `error`.
A balanced finite interval leaves open the effects of higher orders,
angular quadrature, meridian resolution and other symmetry classes.
Use `check.solution.stability(orders=...)` with a wider set including
symmetry-breaking modes.

## Choose the equilibrium solver

The default `solver="direct"` factors a symmetric band. This is efficient
for a few interacting orders and gives a definiteness test on that space.
A high-order [weld-land](lands.md) solution can spend most of its time
building and factoring interactions between pairs of harmonics.

```python
result = model.solve(
    ts.Case(name="bend"), loads=[ts.BendingMoment(moment=3e6)], solver="krylov"
)
print(result.iterations, result.products, result.residual)
check = result.stability(orders=range(21))
print(check.ratio, check.equilibrium_residual)
```

`solver="krylov"` uses the same constrained residual and stopping checks.
The operator applies the Hessian in physical space and integrates against
the Fourier basis. It includes the forces acting on the second variation
of joint rotation. A per-order Cholesky transformation \(T\) satisfies
\(T^T K_{\mathrm{acreage}} T=I\) for the unloaded uniform reference.
The solve for a Newton increment uses
\(T^T K T y=-T^T R\), with \(\Delta q=T y\).
This keeps the symmetry of the tangent. The only per-order factors have
the bandwidth of the meridian, independent of the number of harmonics.
For many applications of one tangent the solver caches integrated
physical blocks up to 128 MiB. The basis, fields, compiler and work
arrays need additional memory.

For geometrically linear response use [conjugate gradients](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.cg.html).
Only the land corrections are needed in addition to the identity. For
updated equilibrium use [MINRES](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.minres.html),
which permits indefinite iterates. Normalize each transformed right
hand side, including stress adjoints. `products` counts the applications
of the transformed tangent, including explicit residual checks.
The outer convergence test always checks the original equations.
A failed Krylov direction raises `ConvergenceError`. Inspect the load
step and compare against a smaller direct solve.

An iterative nonlinear solve leaves `positive_definite=None` and
records `equilibrium_tangent_unchecked` in strength results. Convergence
alone gives no sign test. `stability` and `buckling` still search for
loss of stiffness in the requested trial orders. Select `solver` in
`solve` and `buckling`, including [study jobs](studies.md). Response
sensitivities follow the equilibrium solver. Arc-length tracing uses
the direct band.

### Measured cost of high-order equilibrium

Run `uv run --extra solver python benchmarks/krylov.py --study`.
The problem is [Design 1 with six lands](../validation/orthogrid-cylinders.md#add-six-longitudinal-weld-lands),
inward ribs, 24 elements, −1,000 kip axial load and no pressure. Keep
multiples of six. The table gives the median of three nonlinear solves
after the first at each size, using a relative tolerance of \(10^{-9}\).
The two methods use separate model instances. Results are from an
Apple M5 Pro, Python 3.12.13, NumPy 2.5.1, SciPy 1.18.1 and
Numba 0.68.1 with ten threads.

| Highest order | Free coordinates | Direct (s) | Krylov (s) | Direct band (MB) | Midspan pickup | Wider imbalance |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 1,279 | 0.0121 | 0.0179 | 1.17 | 2.31642 | 0.0208 |
| 96 | 4,687 | 0.1253 | 0.0525 | 15.68 | 2.30511 | 0.0149 |
| 192 | 9,231 | 0.8074 | 0.1092 | 60.84 | 2.30596 | 0.0220 |
| 384 | 18,319 | — | 0.2896 | 239.63 | 2.30517 | 0.0230 |
| 768 | 36,495 | — | 3.2406 | 951.11 | 2.30489 | 0.0316 |
| 1,152 | 54,671 | — | 6.0104 | 2,134.44 | 2.30484 | 0.0415 |
| 1,536 | 72,847 | — | 9.7057 | 3,789.63 | 2.30480 | 0.0239 |

The band size is calculated for one array in float64. The benchmark
skips the large direct jobs. Cumulative high-water resident memory for
the entire process, including earlier direct solves, was
1.27 GB. First Krylov solves ranged from 0.023 to 9.716 s
with compiled kernels on disk. The largest relative difference in the
full solution vector across the three pairs was 4.82 × 10⁻¹².

The jump at order 768 comes where the physical blocks need 137 MiB,
up from 70 MiB at order 384. Above the 128 MiB cache limit, every
Krylov product evaluates the tangent again. The last three rows
therefore trade time for bounded storage. At order 1,536 the earlier
JAX solver took 2.42 s on this problem.

At the last two levels, pickup differs by less than 0.002%, but the
inward land-edge hoop stress moves from 301 to 293 psi. The check adds
the next two multiples of six. That imbalance persists even with a tiny
Newton residual. More angular terms alone do not establish edge stress
accuracy. These timings cover equilibrium only. Buckling requires
additional equilibrium and stability calculations.

## Check the answer

Run `uv run --extra solver python benchmarks/coupled.py`. This example
uses the shell above and a 3 MN m moment. Vary one resolution at a time.

| Elements | Orders | Angles | Midspan minimum N11 (kN/m) | End radial order 2 (mm) |
|---:|---|---:|---:|---:|
| 40 | 0–1 | 5 | −238.870 | excluded |
| 40 | 0–2 | 9 | −244.379 | 2.22169 |
| 40 | 0–3 | 13 | −244.925 | 2.25002 |
| 40 | 0–4 | 17 | −244.978 | 2.25637 |
| 80 | 0–4 | 17 | −244.980 | 2.25864 |
| 80 | 0–4 | 33 | −244.980 | 2.25864 |
| 80 | 0–6 | 25 | −244.988 | 2.25913 |

At small load the tube formula follows from integrating the axial stress
times the arm \(R\cos\theta\) over the circumference. The peak line load
is \(M/(\pi R^2)\). At 1 MN m the linear shell gives 79,577.33 N/m at
midspan against 79,577.47 N/m by this calculation. The tests also check
reaction work, rotation of the full solution, the derivative of the
assembled residual, symmetry between a repeated sector and full revolution,
and the quadratic growth of ovalization in the small-load limit.

## Can the bent shape buckle at a shorter wavelength?

Use the displacement solution as the base state and admit more waves in
the perturbation. Include every equilibrium order in the test space.

```python
check = result.stability(orders=range(25), angles=73)
print(check.ratio, check.dominant_order)
print(check.equilibrium_residual, check.residual)
print(check.energy_fractions)
```

`ratio` estimates the least current tangent work divided by the elastic
work of the same displacement in the unstressed reference. A value of
one is the unloaded result. A negative value supplies a direction of
negative work at the current shape. A positive Ritz value on selected
orders still needs checks of convergence and coverage. This ratio has
no interpretation as a load multiplier.

The two residuals answer different questions. `equilibrium_residual` tests
the forces of the original displacement field against **all** retained
perturbations. It uses the original force scale. A larger imbalance calls
for more terms in the equilibrium solution. `residual` checks the
eigenvector in reference energy coordinates. A small eigenvector residual
can occur even when the equilibrium needs refinement.

For the 40-element example, use orders 0 through 24 and 73 angles in
every stability check. Vary only the highest order used for equilibrium.

| Equilibrium through | Equilibrium residual on the wider space | Least work ratio |
|---:|---:|---:|
| 3 | 1.61 × 10⁻³ | 0.6847694 |
| 4 | 6.45 × 10⁻⁴ | 0.6839902 |
| 6 | 1.77 × 10⁻⁵ | 0.6834484 |
| 8 | 8.60 × 10⁻⁸ | 0.6834340 |
| 10 | 5.52 × 10⁻⁹ | 0.6834340 |

The mode contains several harmonics. `energy_fractions` gives each
order's fraction of **reference elastic** work. Order four carries the
largest share here. `check.at(theta)` reconstructs the nodal displacement
vector normalized by its largest absolute real Fourier coefficient.

When the two stiffness bands and their factor fit in 1 GiB, Tensyl
solves directly in each requested space. It factors \(K(q)-sK_0\)
with a shift \(s\) below the least work ratio and searches the inverse
problem. A second positive factorization gives `check.bound`, a lower
bound on the ratio in **this space**. It says nothing about omitted
orders or an imbalance in the equilibrium. The denominator uses the
unloaded acreage stiffness throughout, including under the lands.

Larger problems use products and return `bound=None`. Tensyl forms
a narrow reference band for each wave and factors it by
Cholesky. Let \(T\) apply the inverse adjoint of these factors, including
boundary constraints and the factor \(\sqrt{2}\) for sine and cosine
normalization. Then \(T^T K_0 T=I\). The symmetric eigensolver requests
products \(T^T K(q) T v\). For repeated products Tensyl integrates
the meridional stiffness conjugate to the 12 element values and their
first and second angular derivatives. This gives a 36 by 36 physical
matrix at each angle without storing pairs of harmonics. Where the
angular grid and equilibrium share a repeated sector, apply that
matrix to the independent perturbations in every copy. A tapered
[land](lands.md) uses its own angle at each meridian station.

The matrices belong to one equilibrium. Above 128 MiB of retained
stiffness per operator, Tensyl evaluates the element tangents as it
applies them. This limit excludes the mesh, solver workspace
and compiled kernels. Tests compare the two products and check work
against direct assembly including pole constraints. For an axisymmetric load the tests compare both sides
of a pressure instability with the independent [order scan](stability.md).

### A zero mode can be missed

On a diagonal test with spectrum zero followed by 359 values evenly
spaced from 0.03 through 1.8, a one-vector search with relative
tolerance \(10^{-7}\) returned 0.03. Its eigenpair residual was small.
A similar omission occurred near a turning point of a six-land tube.
The matrix-free search subtracts twice the identity in the unloaded acreage metric
during the smallest-eigenvalue iteration. This moves the critical
eigenvalue near −2 while preserving ordering and eigenvectors. The
reciprocal linear problem adds twice its sampled operator scale when
searching for the largest eigenvalue without a land correction.
Always evaluate the final work and residual on the original operator.

The spectrum of a lightly loaded panel can be tightly grouped near
the unloaded ratio of one. If a restarted iteration stalls with at
most 768 free coordinates, Tensyl retries with space for the entire
basis. A six-element barrel with one loaded arc checks this result
against a dense symmetric eigensolve. When a stability check still
fails, a sweep retains the service probes and marks that row as
unconverged.

## Separate the sector phases

An equilibrium with six identical sectors can lose stiffness in a mode
that reverses sign at each seam. Constraining the mode to repeat once
per sector would discard that candidate. For a periodic equilibrium
request all trial orders and compare the families.

```python
from tensyl import study

drawing = study.prepare(study.parse(study.example("lands")))
state = drawing.model.solve(drawing.cases["compression"])
result = state.cyclic_stability(orders=range(49))
print(result.table())
print(result.governing.dominant_order, result.governing.resolution())
print(state.equilibrium_error(orders=range(0, 61, 6)))
```

`angles` counts quadrature points per **equilibrium sector** in
`cyclic_stability`. To compare a full-circle search over consecutive
orders including one, pass `angles=result.repeats * result.angles` to
`stability`. `result.modes[k]` contains the lowest estimated mode of
family \(k\). Its translation coefficients retain the constant slot,
which is zero outside family zero. `result.orders` records the entire
test space. Missing orders stay missing. A full circumference model
with no rotational repetition uses `stability` directly.

With edge enrichment a phase can carry motion even when no ordinary
order in the requested list belongs to that phase. For such a mode
`edge_fraction` is one and `dominant_order` is `None`. The constant
slot is still zero. Use `mode.at(theta)` to see the physical motion.

### Why two phase evaluations suffice

Let \(R\) be the greatest common divisor of the retained equilibrium
orders. The loading, supports, lands and equilibrium repeat every
\(2\pi/R\). Rotating a complex harmonic by one sector multiplies it
by \(\exp(2\pi i n/R)\). The sum of these phase factors over the
sectors vanishes unless \(n\) is divisible by \(R\). Hence the work
between two real harmonics vanishes unless their sum or difference
is a multiple of \(R\).

Put orders \(n\equiv \pm k\bmod R\) in one real family. In sector
\(j\) its field is \(a\cos(2\pi jk/R)+b\sin(2\pi jk/R)\).
For \(k=0\), or \(k=R/2\) for even \(R\), only \(a\) contributes.
For all other families the squared weights average to one half and
their product averages to zero. Apply the same sector tangent to
\(a/\sqrt 2\) and \(b/\sqrt 2\). The same identity applies to the
joint slope projection, its second variation, and quadrature over
each [physical land](lands.md). All phases remain admissible.

Tests compare the embedded action of each block with the full vector
on a cone with an interior joint, two lands per sector, axial pressure
gradient and phased ring load. Additional checks include a sphere with
poles, odd sector count, sparse orders, the cached and uncached products
and a mode that breaks the equilibrium symmetry.

### Check all families at the same preload

Run `uv run --locked --extra solver python benchmarks/cyclic.py --study`.
These are warm median seconds for three searches on the same state on
an Apple M5 Pro, Python 3.12.13, NumPy 2.5.1, SciPy 1.18.1 and
Numba 0.68.1 with ten threads. Both methods use
[Design 1 with six weld lands](../validation/orthogrid-cylinders.md#add-six-longitudinal-weld-lands)
and the same physical angular quadrature. Force is compressive in kip.

| Elements | Ribs | Force | Highest order | Full size | Largest family | Full (s) | All families (s) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 12 | Inward | 2000 | 24 | 3431 | 1120 | 0.1333 | 0.0275 |
| 24 | Inward | 2000 | 48 | 13775 | 4544 | 1.4062 | 0.1875 |
| 24 | Outward | 3700 | 96 | 27407 | 9088 | 1.3018 | 0.7729 |
| 24 | Outward | 3700 | 144 | 41039 | 13632 | 3.3822 | 2.0199 |

The largest absolute difference in governing work ratio was 2.4 × 10⁻¹⁵.
In the last case the four minima were 0.070591 (order 12), 0.069619
(11), 0.069512 (10) and **0.065987 (9)**. A sector-periodic check
alone misses the last three. The storage limit applies separately to
each family. A family can fit even when the full calculation requires
iteration. The timing advantage depends on clustering and problem size.
For example, at order 144 the earlier iterative family search took
0.55 s. Factoring and bounding the minima costs more on that problem.

Agreement checks the symmetry reduction. Extending the equilibrium
test by two further multiples of six still exposes a relative imbalance
of 0.00684 in the last case. Check both the wider equilibrium and the
local applicability of smearing before using any load estimate.

## Follow a load path that can break symmetry

Consider the same cantilever with a two-lobed radial preload at its free
edge. Increase the external pressure and hold the ring load constant.
Allow odd orders in the stability search even though the equilibrium
was solved on two identical halves.

```python
even = tube.fourier(orders=[0, 2, 4, 6, 8])
path = even.buckling(
    ts.Case(name="drawdown", pressure=-12_000, caps=True),
    preload_loads=[ts.RingLoad(order=2, cosine=(0.0, 1000.0, 0.0))],
    orders=range(13),
    angles=55,
    intervals=3,
    rtol=1e-4,
)
print(path.status, path.lower, path.upper)
if path.factor is not None and path.upper_check is not None:
    print("Pressure (Pa)", -12_000 * path.factor)
    print("Dominant order", path.upper_check.dominant_order)
```

The bracket is approximately 10,502.9 to 10,503.9 Pa of external pressure.
Order three carries most of the mode energy. The same perturbation does
positive work at the lower end and negative work at the upper end.

`preload` and `preload_loads` stay fixed. The increment case and `loads`
scale together. All end forces are dead loads. The first sampled interval
with a change of sign is refined by bisection. Check `samples`, including
the two residuals, and `rejected` for failed equilibrium trials. A coarse
scan can skip a crossing. Force control can fail at a limit point. Use [continuation](continuation.md)
to trace a load reversal.

The default `equilibrium_tolerance=1e-5` is a numerical reporting threshold.
If any accepted equilibrium exceeds this relative imbalance on the wider
perturbation space, the bracket stays visible, `status` becomes
`"unresolved_equilibrium"` and `factor` is withheld. Truncating the same
equilibrium at order two gives almost the same apparent pressure but a
maximum relative imbalance of 0.185. Retaining the even orders through
eight brings it below 5 × 10⁻⁷. `"unresolved_mode"` flags a missing signed
witness. `"no_loss_sampled"` carries no multiplier.


### Check each family along a loading path

Supply `cyclic=True` to `model.buckling(...)` on a repeated Fourier
model or `path.buckling(...)` after continuation. Then `angles` counts
points per equilibrium sector, as in `cyclic_stability`. The solver
reuses the elastic factors for each phase. Within the band storage
limit, one Cholesky test per family gives the sign at each sample.
Tensyl solves for the mode at the bracket. A family too large for
the direct check needs an iterative solve to establish its sign.

Use `result.sample_count` to count points. Reading `result.samples`
also solves for any outstanding modes and retains their readings.
Inspect `sample.family_ratios` for the pairs of phase index and work
ratio. Automatic refinement requests this history to compare families
as the test space grows.

The reported `orders` cover the requested test space. Each witness
contains its family's orders plus a constant column, so use `mode.at`
or `mode.coefficients` with `mode.orders` to reconstruct it. To check
the bracket, the solver applies the lower tangent to the **same upper
mode**, including its sector phase. This remains valid if two families
exchange rank between the endpoints. An unresolved wider equilibrium
still withholds the multiplier.

## Cost of a tangent product

Run `uv run --extra solver python benchmarks/tangent.py`. The test uses
24 elements and [Design 1](../validation/orthogrid-cylinders.md) with six
axial lands under 1,500 kip compression. The equilibrium retains multiples
of six. The perturbations include every order up to the listed maximum.

| Highest order | Streamed tangent (ms) | Reused stiffness (ms) | Setup (ms) | Stored blocks (MB) |
|---:|---:|---:|---:|---:|
| 12 | 2.84 | 0.454 | 0.947 | 4.48 |
| 24 | 5.086 | 0.729 | 1.292 | 6.72 |
| 48 | 9.79 | 1.679 | 1.859 | 11.2 |
| 72 | 16.754 | 3.248 | 2.793 | 15.68 |

These are separate warm medians for 30 applications and five setup
runs on an Apple M5 Pro, Python 3.12.13, NumPy 2.5.1, SciPy 1.18.1
and Numba 0.68.1 with ten threads. The largest relative vector
difference was 1.94 × 10⁻¹⁵. A full search
also pays for compilation, equilibration, construction of the metric and
eigensolver iterations.
