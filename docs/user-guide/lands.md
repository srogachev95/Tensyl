# Longitudinal lands

A thicker strip between panels can carry more axial force than the surrounding
skin. A weld land can also have much less bending stiffness than the ribs it
replaces. Keep the land section and its angular extent explicit. The ribs in
the acreage retain their usual smeared stiffness.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(70e9, 0.33, density=2700)
skin = ts.prepare(ts.Skin(thickness=0.002, material=metal))
seam = ts.prepare(ts.Skin(thickness=0.004, material=metal, offset=-0.001))
tube = ts.Shell(surface=ts.Cylinder(1.5, 4.0), section=skin, elements=48)
bands = ts.Land(section=seam, count=10, width=0.075)
print(bands.area(tube), bands.mass(tube))
```

The ten lands occupy 3 m². `mass(tube)` counts the complete shell with
that much acreage **replaced** by the land section. Here the mass and
pressure geometry use the common reference radius. The negative
[offset](prepared-wall.md#keep-a-plate-face-flush-at-a-thickness-step)
keeps the outer surfaces flush.

### Size a land alongside its panel

```python
base = ts.Assembly({"wall": tube}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
model = base.with_regions({"wall": (bands,)}).fourier(orders=range(0, 81, 10))
print(model.dimensions, model.mass_gradient())
changed = model.resize({
    "wall.thickness": 0.0022,
    "wall.land.width": 0.068,
    "wall.land.thickness": 0.0044,
    "wall.land.offset": -0.0011,
})
print(model.mass, changed.mass)
```

Here an extra millimeter **of width** on all ten strips replaces
0.04 m² of sheet. It adds 0.216 kg, the difference in thickness times
the displaced area and the density. An extra millimeter **of gauge**
on the original lands adds 8.1 kg. The angle changes neither mass nor
replaced area. The meridian, supports, count and Fourier orders stay
fixed in `resize`. Change the count with a new `Land` and check that
the selected orders can resolve the new layout.

Place the first center at `angle` in radians. The others follow at
\(2\pi/\mathrm{count}\). Choose either a fixed arc `width`, with included
angle \(w/r\) on every ring, or a fixed `span` in radians. The distinction
matters on heads, cones and circular transitions. `bands.aperture(radius)`
returns the included angle. `bands.contains(radius, theta)` broadcasts over
positions and counts both boundary lines as part of the land.

Terminate fixed-width lands before they overlap at small radii. A polar
fitting or a uniform crown belongs on a separate part. The check includes
an interior radius minimum of a concave circular transition.

## Solve with the land and acreage together

Continue the drawing above. Keep both ends clamped for this numerical
exercise. You can change the supports and attach further parts in
[the same assembly](assembly.md).

```python
edge = ts.Edge.clamped()
base = ts.Assembly({"tube": tube}).prepare(start=edge, end=edge)
model = base.with_regions({"tube": (bands,)}).fourier(orders=range(0, 81, 10))
load = ts.Case(name="fill", pressure=50000, caps=True)
state = model.solve(load)
print(model.mass, state.residual)
a = state.at("tube", u=0.5, theta=0.025)
b = state.at("tube", u=0.5, theta=0.025, region="acreage")
print(a.membrane_force, b.membrane_force)
```

Place any number of named regions directly on a shell. Use the same
shell in a chain or a stage. The limits are fractions of the part parameter.
A termination inside an element splits the work integral. Place a node
there as a separate mesh check if a peak matters.

```python
seams = ts.Pattern(count=6, width=0.04)
patches = ts.Pattern(count=3, span=0.1, angle=0.3)
barrel = ts.Shell(surface=tube.surface, section=skin, elements=24, regions=(
    seams.region("splice", seam),
    patches.region("doubler", seam, start=0.1, end=0.8),
))
```

Width follows the local radius. Adjacent bands may touch. Overlaps are
rejected. For multiple or terminated regions, each sample row covers one
continuous arc on one element subinterval. Call pickup at occupied stations.
Each named group gets its own strips and half of each neighboring gap.
The sum of the signed strip and panel forces over groups covers the ring.

In the first example, `base` is the uniform model.
`model.mass` includes the changes to the acreage. A vector query must
share one section. Split mixed stations with `bands.contains`. At a
boundary the displacement field is continuous. Evaluate its two
constitutive limits separately. A sharp edge can require much higher
orders for curvature than for displacement.

### Integrate the physical boundary

For each meridional integration point, let \(W_a\) and \(W_l\) be the
acreage and land strain energies including prescribed thermal strains.
On the retained sector \(S\) use

\[
\int_S W_a\,d\theta+
\sum_j\int_{\theta_j-\beta/2}^{\theta_j+\beta/2}
(W_l-W_a)\,d\theta .
\]

Here \(\beta=w/r\) or the given span. This is exactly the piecewise
integral before discretization. Integrate the first term on the ordinary
[angular grid](coupled.md), and the differences with Gauss–Legendre
quadrature. Count [pressure work](../theory/shell-energy.md) once on the
common [pressure face](assembly.md#locate-the-pressure-surface). The wall changes at the drawn edges regardless of the
displacement orders. The same integrals enter equilibrium, Newton steps
and the action of the loaded tangent. This construction implements the
distinction between smeared acreage and a separate land used in
[Thornburgh and Hilburger (2010), section 2](https://ntrs.nasa.gov/citations/20110004012).

For a highest retained order \(n\), a membrane energy product can reach
order \(4n\), or phase \(2n\beta\) on the mapped half interval. The initial
Gauss count is \(8+\lceil 2n\max\beta\rceil\) per band. This numerical
choice gives margin for integrating smooth trigonometric terms. Test
convergence independently with `Land(quadrature=...)` to raise the minimum.
The curvature terms are nonpolynomial. Tests compare closed-form angular
moments on a cone, rotated load responses, differentiated residuals,
and full-circle work for nonsymmetric perturbations.

### How does the response change when the land moves?

```python
centre = ts.Probe("tube", "N11", u=0.5, theta=0, region="land")
bay = ts.Probe("tube", "N11", u=0.5, theta=bands.period / 2, region="acreage")
slopes = state.linearize(
    {"centre": centre, "bay": bay},
    wrt=("tube.land.width", "tube.land.thickness", "tube.land.offset", "tube.thickness"),
)
print(slopes.table())
```

Thickness and offset change the constitutive work only where the
corresponding material is present. A width change moves both boundaries.
Write \(g(\theta)\) for the land minus acreage internal force density
at fixed displacement, evaluated with the same Fourier test function.
For an angular interval \([a,b]\), the derivative of that correction
with respect to `angle` is \(g(b)-g(a)\). For `span` use
\((g(b)+g(a))/2\). For `width` divide the span derivative by the
local radius. These are endpoint terms from differentiating the integral.
They enter the [equilibrium sensitivity](sensitivity.md#what-is-differentiated)
alongside temperature, joint rotation and the rest of the shell.

The probe stays at its original angle. Width, span and angle derivatives
of stress or section force are undefined when an edge moves through it.
Choose a point inside a region. At the edge itself, vary only stock,
loads or other quantities that keep the material at the probe fixed.
Displacement and strain in the retained Fourier basis stay continuous.
Refine both the angular expansion and land quadrature before using a
slope for sizing. Recompute any buckling limit after changing the land.

### What the sector excludes

Ten identical bands admit the displayed orders under uniform pressure.
A lateral load or different band counts elsewhere can require a larger
sector. The greatest common divisor of the retained orders must divide
every land count. Always test additional orders. A new order that breaks
cyclic symmetry can buckle even when it is absent in the equilibrium.

The stability quotient uses the **uniform acreage** unloaded elastic
energy as its positive metric. Its sign tests the tangent with lands.
Its magnitude depends on the chosen metric. A check that adds only
symmetry-breaking orders can have a tiny equilibrium residual by symmetry.
Also add higher multiples of the land count to test the equilibrium basis
itself. The reported modal pitch comparisons use the acreage drawing.
They do not establish resolution at a land.

For a zero-Poisson cylinder with two centered gauges in a two-to-one
ratio under prescribed shortening, both regions have identical axial
strain and a two-to-one ratio of line loads. The end reaction follows
from the integrated cross-sectional area and the derivative of the Green
strain. This is a useful exact test. Once offsets, lateral strain,
pressure or changing radius enter, solve for the actual load sharing.

## How much force does the land pick up?

```python
import numpy as np

sharing = state.pickup("tube", u=np.linspace(0, 1, 21))
print(sharing.select("u", "land_mean", "acreage_mean", "pickup", "land_share"))
print(state.equilibrium_error(orders=range(0, 101, 10)))
```

Use the arc mean of the signed meridional resultant \(N_{11}\) on each
region. `pickup` is the land mean divided by the acreage mean. The signed
integrals `land_force` and `acreage_force` include the reference radius,
and `land_share` divides the first by their sum. These quantities refer to
material axes on the reference circle. Use the support reactions for a
global balance with finite rotations.

In bending, tensile and compressive forces can cancel around a circle. Set
`by_land=True` to see each distinct land and the two half panels next to
it. `theta` gives the land center in radians. `copies` counts equivalent
patches already included in the reported forces. A denominator within
\(\sqrt{\epsilon_\mathrm{machine}}\) of zero relative to the largest
sampled \(|N_{11}|\) gives a null ratio and a finding. The minimum
`quadrature` per land and per half panel can be increased independently.

### Identify the missing harmonics

```python
spectrum = state.equilibrium_spectrum(orders=range(0, 121, 10))
print(spectrum.filter(~spectrum["retained"]).sort("residual", descending=True))
```

Each row tests one order. `cosine` and `sine` give the scaled maximum
imbalance of the free equations for each phase. The constant uses the
cosine column. `residual` is their maximum. The largest entry over the
table is `state.equilibrium_error`. The study output under
`equilibrium_check.spectrum` contains the same rows for `check_orders`.

A high force residual on a stiff short wave need not correspond to a large
displacement. `correction_energy` weights the imbalance \(r_n\) by the
compliance of the unloaded, uniform acreage. For the real per-radian
equations, including both phases, this is
\(\pi r_n^T K_{a,n}^{-1}r_n\) in units of work. It is the elastic energy
associated with balancing that residual on the reference wall. Use it
to choose harmonics to add. It does not bound stress error or the change
in a buckling factor. Check again after enrichment. Keep the full range
of symmetry-breaking orders in the stability calculation.

### One check on angular convergence

With the example above, change Poisson's ratio to 0.30, use 24 uniform
elements and retain multiples of 10 through each listed order. At midspan,
the averages settle more quickly than the inward hoop stress just inside
the land boundary. The last column tests equilibrium against the next two
multiples as well. It is a normalized force imbalance, with the same
definition as in [coupled stability](coupled.md).

| Highest order | Pickup | Land share | Inward hoop stress at 0.025 rad (MPa) | Wider imbalance |
|---:|---:|---:|---:|---:|
| 20 | 1.406 | 10.84% | 20.87 | 0.184 |
| 40 | 1.137 | 8.95% | 13.74 | 0.130 |
| 80 | 1.052 | 8.34% | 20.44 | 0.037 |
| 120 | 1.037 | 8.23% | 14.35 | 0.119 |
| 160 | 1.016 | 8.07% | 14.45 | 0.077 |
| 200 | 1.012 | 8.05% | 16.66 | 0.054 |

The last row still leaves a substantial imbalance. Repeat the checks over
several order ranges and meridian meshes. Resolve the actual transition
in a detailed model before using an edge stress to set a margin.

### Find stresses on the correct side

```python
panel = state.sample("tube", region="acreage")
land = state.sample("tube", region="land")
extremes = state.strength()
row = extremes.filter(region="land", quantity="sigma11", extreme="min").row(0, named=True)
point = state.at(row["part"], u=row["u"], theta=row["theta"],
                 side=row["side"], region=row["region"])
print(row["fiber"], point.skin_stress(face=row["fiber"]))
```

The two grids include separate values at each shared edge. `side` selects
the meridional element, while `region` chooses the angular side.
[Strength envelopes](strength.md) include a `review_land_boundary` finding
on both regions. Each section supplies only the features it contains.
For example, a bare plate replacing orthogrid has face stresses, and the
neighboring panel also has member stresses. `Probe` accepts the same
`region` keyword for individual responses.

`state.resolution()` samples each region with at least four intervals per
strip. Its energy fractions use the physical angular extent. Compute
angular differences within each strip separately, including when several
copies occur in one sector. For a strip that narrows in angle as radius
increases, subtract the change from following the moving sample position,
\((\partial y/\partial\theta)\Delta\theta\), before estimating the
meridional gradient at fixed azimuth. Refine both sample counts to check
these estimates. They describe variation within a region and exclude the
discontinuity at the edge.

## Let the drawing choose harmonics

Call `solve` on the prepared assembly before choosing any orders. The
same controls apply to a chain and a stage. A chain with no angular
features retains its axisymmetric fast path.

```python
model = ts.Assembly({"barrel": barrel}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
load = ts.Case(name="pull", axial_force=2000)
solution = model.solve(load, accuracy=ts.Accuracy(max_order=48, max_pairs=12))
report = solution.convergence
print(report.status, report.orders)
print(report.table().select("orders", "checked", "force", "motion", "work"))
replay = model.fourier(orders=report.orders, enrichment=report.limits.enrichment).solve(load)
```

The initial period follows the greatest common divisor of the counts on
all regions, pads and load footprints and the applied harmonic numbers.
Six seams and four pads permit even orders. One loaded pad also needs odd
orders. Every nonzero order has a sine and cosine coefficient. Refinement
keeps the meridional nodes fixed. A nonlinear stage solve carries the
preceding displacements onto the richer basis. It evaluates the loads,
liquid levels and tangent again at the new resolution.

Each step checks additional test functions and solves for the corresponding
motion correction in a positive reference stiffness. On a chain this metric
uses the acreage. On a stage it includes the regions and pad springs. The
force test excludes held reactions. It divides moments by a reference length
and normalizes by the applied load scale. The motion test multiplies rotations
by that length, then checks the maximum relative correction at parts and
connections. The work test divides correction energy by reference elastic
energy. Both motion and work also check the change since the preceding solve.
In each convergence history row, `predicted` locates the largest elastic
correction and `observed` locates the largest change from the last solved
basis. The first solve has no observed change. Both records name the part,
station `u`, component, ring if applicable and normalization group. Divide
`scaled` by `reference` to recover the ratio. The larger ratio gives
`motion`. A large slope correction can coexist with a small change in a
specific line load. Compare that load at the same location.

The motion denominator has a floor of the square root of machine epsilon
times peak assembly motion. These are dimensionless engineering checks.

`resolved_on_mesh` requires all three checks and a preceding solve.
`order_limit` and `solver_limit` retain the last estimate for inspection.
A failed first solve still raises the solver error. The reported order list
replays the calculation. Check the meridian mesh, the stability search and
one-sided stress extrema separately. A near-zero Newton residual alone
cannot establish angular resolution. A sharp jump in a traction can require
many more harmonics than a displacement.

When enlarging the space the solver keeps the applied orders and
prioritizes the largest free imbalance and the largest omitted
correction work. In a coupled calculation the work attributed to a
single order can be negative. Its magnitude helps select the next
orders. The acceptance check uses the total quadratic form.

An automatic stability check on a fixed equilibrium also tests beyond
the retained harmonics. For example, solving the six-land NASA barrel
through order 48 and testing only modes through 48 would miss the
prestress imbalance at 54 and 60. Tensyl retains the reciprocal eigenvalue
and withholds the factor when this check fails. Resolve automatic
equilibrium before asking for derivatives. A prescribed basis supports
derivative comparisons on that same basis.

## Resolve a bonded edge

Use `base.fourier(orders=(0, 10, 20), enrichment="fixed")` on a tenfold
drawing to add edge functions at fixed order. Pass patterned actions in
`loads=` when preparing a fixed basis for a path. Include the preload and
the increment. Choose `enrichment="off"` to replay ordinary Fourier.
Inspect `model.space.knots` in radians on one sector, `space.orders`,
`space.width` and `space.theta`. Added coordinates follow the sine and
cosine pairs. They are combinations of functions at the edges. Use
`at` for physical motion and `edge_fraction` for their share of the
mode's reference energy.

Use `model.space.record()` to save the orders, minimum quadrature,
slope transition and physical owners of the edges. Coincident cuts
share a knot and keep each owner. A cyclic mode also records the
sector from which the full circumference rule was constructed.
Use `type(model.space).from_record(record)` for a replay with the
same solver revision.

The section still changes abruptly. Periodic cubic and quartic functions
permit a change in curvature without opening the seam. A rounded quadratic
adds a steep change of slope while keeping a common tangent plane through
finite rotations. Its transition half-width is 0.2% of the closest edge
spacing. With an odd number of unique edges only cubic and quartic
functions are used. Point stresses and moments inside this numerical
transition are sensitive to the approximation. Check section averages
and values outside the transition separately.

On a changing radius the integration follows the physical width at every
station. The extra functions stay at the angles of the ends and midpoint
of the strip. This approximation preserves the meridional derivatives
of the chosen displacement field. Check short transitions separately by
splitting the part and increasing the angular resolution. Keep fixed-width
regions away from a pole.

When a sector calculation is tested around the full circle, a small
displacement error at a close pair of edges can give a large bending
error. Tensyl copies the common Fourier coefficients, projects the
additional waves, then fits the remaining second angular derivative
by weighted least squares on the extended rule. This preserves the
constant term and checks the part of the motion that enters curvature.
On a tapered land the number of active integration points can change
with station. The stiffness calculation retains each station's complete
rule wherever the sectors would otherwise include different amounts of
padding. For a fixed-order linear buckling check the larger of the
sector and full trial-space imbalances governs the reported factor.

One check uses a four-element frustum with six 0.2 m lands, a 1 MN
compressive increment and trial orders zero through six. The first
mode has dominant order three and a multiplier of 27.23504. A dense
check solves all 2,663 free coordinates together. It shares the mesh
and trial functions, differentiates the point energy independently,
and splits a separate integration rule at every physical edge.
The reciprocal loads agree within 2 × 10⁻¹³ relative error. This checks
the calculation on that mesh. A design study still needs refinement.
From a source checkout, run
`uv run --extra solver --group reference python tests/reference_taper.py`.

### Decide which readings have settled

For a patterned drawing, pass `accuracy=ts.Accuracy()` to the prepared
assembly's `solve`. Automatic selection adds edge functions for changes in
section, finite attachment pads and distributed arc loads. Pass
`enrichment="off"` in Accuracy to check ordinary waves alone. The
meridian mesh stays fixed. Pass a mapping of names to probes or peaks
as `probes`. Supply an optional `absolute` mapping in each reading's own
units, particularly for nearly zero readings.

```python
readings = {
    "rim": ts.Probe("tube", "radial", u=0.5),
    "seam": ts.Probe("tube", "M22", u=0.5, theta=0.025),
}
state = base.with_regions({"tube": (bands,)}).solve(
    load, probes=readings, accuracy=ts.Accuracy(max_order=40, max_pairs=4)
)
print(state.convergence.outputs())
print(state.convergence.quantity("rim"))
```

Each reading has a `quality` of `settled`, `estimate` or `unavailable`,
with a `reason` and suggested `action`. Compare the requested result,
even when the largest slope correction occurs elsewhere. A new location
or growing predicted correction can prompt one more angular refinement
within the cap. When two coordinates agreed to the square root of
machine precision in the preceding solution, swapping their order
alone does not count as a new location. The history retains their
`tied_indices` alongside the governing index.
A still-changing requested response or failed balance
can need more levels. An edge flag is separate from `numerical`.

`resolved` remains strict for the whole field and derivatives. A stable
reading can settle while motion still exceeds its threshold.
`complete` also requires
each named quantity to pass. The allowed change is its absolute tolerance
plus `Accuracy.output` times the larger absolute estimate. The default
relative tolerance is 0.005. Readings in the numerical edge transition
retain their value and the status `edge_transition`. A fixed-order solve
has no automatic convergence report. The study report and sweep rows
carry unresolved values for inspection.

In the history, `residual` measures the retained Newton solve. `balance`
checks the retained free forces and moments again on a wider quadrature.
`force` includes the added tests, grouped by physical sine and cosine
pairs at the same station. The edge columns form a separate group.
In an enriched basis a large individual omitted force prompts inspection.
Whole-field resolution requires balance, relative motion and correction work.
Independent readings still require balance and correction work.
Ordinary Fourier also requires the wider force check. Work is the elastic
energy of the correction relative to the displacement energy. These
are screening indicators on this mesh. A stability search needs its own
check of the perturbation space.

Automatic buckling and continuation use the same equilibrium checks at
accepted samples. For an enriched sample, `balance` is the retained
force check and `equilibrium_residual` includes the omitted tests.
Explicit orders retain the wider residual test for a fixed replay.
Use `run.convergence.quantity("factor")` after a chain search. On a
stage use `"critical"`, `"bound"` or `"prediction"` according to the test.
An absent quantity remains unchecked.

A fixed set of perturbation orders can still be used to inspect the
shape after an automatic equilibrium hits its limit. In this case a
linear buckling result keeps the computed reciprocal and mode. Its
`factor` stays empty and its status records the unresolved equilibrium.

### Read a capability test

Compare the actual `equilibrium_orders` and perturbation `orders` in
the history. A coupled stage with default limits normally checks through
orders 8 and 12. On a sixfold stage that includes only one and two
positive multiples of six. Verify the leading designs over a wider
window. When only perturbations widen, the prestress comparison stays
unverified. Use `quality`, `reason` and `action` for the requested
quantity. The strict whole-field flag remains available.

If a test stops at a signed limit, report the tested load and retain
the search range. There is no measured critical load or drift. A
patterned stage that only records the sign of stability at each step
returns an estimated bound and keeps the requirement unresolved. It
does not automatically load beyond the analyst's limit. An actual
crossing must clear the target on both searches. Compare the distance
to the closer edge of the last bracket with five times the larger
shift in its two endpoints. This preliminary screening rule cannot
detect an instability missed between samples.
