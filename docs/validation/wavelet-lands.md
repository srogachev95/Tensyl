# Fourier plus local polynomials

<a id="what-wavelets-buy-at-six-weld-lands"></a>

Will a thicker weld land raise the first buckling load? Ordinary Fourier
through order 48 gets the direction wrong on the inward-rib cylinder.
Tensyl's existing weld functions already get it right. The useful question
is how much accuracy we can buy with the next few unknowns.

**Use local polynomials on the land and adjoining panels.** The
[common calculation](#check-the-common-solver) meets the 0.1% angular
load target on all 70 development drawings with this field. Seven need
a finer mesh along the length to balance the section force. The outward
Design 1 discrepancy with the smeared model remains open.

The early trials below explain how I chose the field. The first trial spent
four angular functions per cyclic family on the edges of the land.
On 46 drawings it cut the worst load difference from 0.270% to 0.048%
at the same number of unknowns. On [24 new drawings](#where-a-fixed-choice-breaks-down)
it missed one load by 3.51%. The [next trial](#how-far-into-the-panel)
put higher-degree functions inside the land and on both adjoining panels.
That was the more useful place to spend the next few coordinates.

The early trials use the sector calculation in `benchmarks/wavelet/`.
The [common solver comparison](#check-the-common-solver) uses an
experimental angular field with the same shell assembly as a regular
Tensyl calculation. The default edge treatment stays in place.
The comparison covers **linear
buckling of a closed cylinder** with six continuous bonded strips. We
can do this work without a full-circle angular mesh. Interrupted
attachments, holes and nonlinear collapse are outside this test.

![A thicker land helps in the split and enriched calculations. On another cylinder the governing mode switches from repeating to alternating.](../assets/validation/wavelet-lands.svg)

Both plots use inward ribs. Each curve on the left subtracts its own
0.200 in result. The split reference and the enriched adaptive curve lie
almost on top of each other. On the right, the two searches start at the
same load. Allowing both a wider Fourier series and compact corrections
finds the alternating buckle on the first refinement.

## What changed in the design decision?

Use the [six-land drawing](orthogrid-cylinders.md#add-six-longitudinal-weld-lands)
from [Thornburgh and Hilburger, NASA/TM-2010-216876, Tables 2.1 and 6.2](https://ntrs.nasa.gov/citations/20110004012).
Design 1 has a skin reference radius of 107.95 in, length 162 in and
six 4 in strips flush with the smooth face. Change only the stock thickness
and the resulting offset. All entries are compression magnitudes in kip
for 24 meridian elements and inward ribs.

| Thickness (in) | Plain 48 | Plain 24 + three wavelet additions | Enriched 48 | Enriched 24 + two adaptive additions | Split 10/28 |
|---:|---:|---:|---:|---:|---:|
| 0.200 | 2909.60 | 2622.23 | 2585.53 | 2585.17 | 2585.07 |
| 0.250 | 2856.82 | 2666.15 | 2626.58 | 2626.33 | 2626.16 |
| 0.300 | 2806.71 | 2697.46 | 2672.58 | 2672.38 | 2672.19 |
| 0.325 | 2788.46 | 2715.06 | 2693.05 | 2692.88 | 2692.68 |
| 0.350 | 2774.25 | 2730.18 | 2710.57 | 2710.40 | 2710.18 |
| 0.400 | 2760.34 | 2749.87 | 2734.67 | 2734.54 | 2734.33 |
| **Change** | **−149.25** | **+127.65** | **+149.14** | **+149.36** | **+149.26** |

A check at 2,680 kip separates the last three methods from the first two.
The 0.300 in land falls below that illustrative requirement and 0.325 in
clears it. Starting with plain Fourier and adding wavelets gets the
ranking right but would still pass the thinner strip. Even eight
additions on the 0.325 in drawing leave 2,695.24 kip inward and
3,920.32 kip outward.

## How far can that conclusion travel?

The first sweep contains **46 landed drawings** and six uniform controls.
It covers both six-point gauge curves, Designs 2 and 3 with both rib
placements, and all three inward designs at widths 1 and 6 in, gauges
0.150, 0.200, 0.325 and 0.400 in, plus two offset changes per design.
The dimensionless offset fraction is 0 for flush stock, 0.5 for coincident
midsurfaces and 1 for the opposite offset.

The comparison column is a separate polynomial expansion on the same
meridian. Split a 60° sector at the land edges. Use cubic Hermite traces
and clamped Jacobi polynomials to complete degrees 10 on the land and 28
on the panel. Share displacement and radial slope. In-plane slopes can
differ. This reproduces the [earlier gauge experiment](orthogrid-cylinders.md#does-increasing-the-land-gauge-help)
at degrees 8 and 20. Both calculations use the same shell energy. A small
difference measures angular agreement on this mesh. It cannot establish
the strength of the hardware.

The table uses the absolute percentage difference from split 10/28.
The 0.1% column is a way to count close answers, with no claim of an
error bound. A shape match requires a squared normalized inner product
of at least 0.99 between the radial modes, integrated around the circle
and summed at the meridian nodes. Different cyclic families have zero
overlap.

| Angular trial space | Median (%) | Worst (%) | Within 0.1% | Shape matches |
|---|---:|---:|---:|---:|
| Plain Fourier 48 | 5.018 | 14.032 | 0/46 | 14/46 |
| Enriched 24 | 0.0365 | 0.8014 | 36/46 | 43/46 |
| Enriched 36 | 0.0236 | 0.4520 | 40/46 | 44/46 |
| Enriched 48 | 0.0167 | 0.2699 | 44/46 | 45/46 |
| Enriched 96 | 0.00691 | 0.02330 | 46/46 | 46/46 |
| Enriched 24 + fixed edge pair | 0.0138 | 0.3750 | 38/46 | 43/46 |
| **Enriched 36 + fixed edge pair** | **0.00749** | **0.04802** | **46/46** | **46/46** |
| Enriched 24 + two wavelet additions | 0.00878 | 0.2401 | 41/46 | 45/46 |
| Enriched 24 + two adaptive additions | 0.00719 | 0.1111 | 45/46 | 46/46 |
| Enriched 24 + four adaptive additions | 0.00445 | 0.03802 | 46/46 | 46/46 |
| Split 6/14 | 0.00046 | 0.00227 | 46/46 | 46/46 |
| Split 8/20 | 0.00013 | 0.00084 | 46/46 | 46/46 |

Enriched 36 with an edge pair and enriched 48 have **the same 18,887
free full-circle coordinates**. The first came closer on 35 drawings.
Against enriched 96, which shares the same slope constraints, the worst
differences were 0.0343% and 0.2562% respectively. The polynomial results
make a particularly good cross-check for this straight, repeated pattern.
Their agreement with a higher degree in the same family gives them an
advantage in this table.

## What the search sees

On each interval, predict the midpoint value and slope from a cubic
through the endpoint values and slopes. The differences from that
prediction vanish for any cubic. Two compact piecewise cubics supply
exactly those two missing coordinates. Both vanish with their slopes at
the outer endpoints. For the underlying construction see
[Ranirina and de Villiers, *On Hermite vector splines and
multi-wavelets*](https://doi.org/10.1016/j.cam.2018.08.007).
The trial columns need not be orthogonal.

Start one hierarchy on the land and one on the intervening panel.
Either hierarchy alone holds the values and slopes at its ends fixed.
Add a third set centered on the physical edge, extending half a land
width to either side on the drawings here. Reflect the pair at the other
edge. Each finer level halves the support. The **fixed edge pair** keeps
just that first value and slope at each edge. The material always changes
at its true position. Only the existing degree-two Bernoulli enrichment
rounds its derivative, over a half-width of 0.002 times the land width.

Clamp the first cut. Clamp the loaded cut except for a single axial
translation. Apply −1,000 kip, with zero pressure and no cap thrust.
The opposite reaction must be +1,000 kip. Use the
[fixed-reference second variation](orthogrid-cylinders.md#separate-two-stability-calculations)
with this linear preload, even where the load exceeds the first predicted
instability. For phase \(k\), use signed Fourier orders \(n\bmod 6=k\),
with the same phase on copies of the compact functions. Solve preload
in phase 0. Search phases 0, 1, 2 and 3 for buckling. Conjugacy supplies
5 and 4. Reflection symmetry gives real matrices and keeps both
reflection parities. The implementation assumes the drawing and loading
have these symmetries.

A candidate can be a compact group or the next six harmonic orders.
Test each separately with the same supports. If \(r\) is the work left
on the enlarged space, rank by

\[
\eta=\sqrt{r^T K_{\rm enlarged}^{-1}r}.
\]

For preload use \(r=(Kq-f)/\sqrt{f^T q}\). For a mode use
\(r=(K+\lambda G)v\) with \(v^T K v=1\). The retained coordinates can
readjust in that elastic solve. Take the largest score over preload and
the first mode of **each** family, add the winning group, then recompute
the preload, geometric stiffness and modes. Holding the old coordinates
fixed instead left the inward plain-24 experiment at 2,778.41 kip after
four additions. Letting them readjust reached 2,708.75 kip.

On 16 of 46 drawings the first two choices were both harmonic. On 25
the search used one of each and on five it used two wavelet groups.
The six uniform controls needed no detail. All 46 landed searches
with four additions still had a candidate above the chosen \(10^{-4}\)
threshold. The archive records the next candidate and `pass_limit`.
The score is a refinement heuristic. It supplies no certificate on
critical load, peak stress or completeness of the angular search.


## How much time did it cost?

The two nominal drawings use 0.325 in stock. These are median wall times
in milliseconds over five warm repetitions on macOS arm64. Each call
builds the angular space, solves the preload, recovers midspan resultants
and searches all four families. Adaptive times include **all** passes,
candidate tests and the last unresolved score. The fixed choices cost
one solve each. Drawing preparation and comparisons with the reference
are outside the clock. Free counts include the conjugate phases of the
full circle. The calculation only factors the independent blocks.

| Method | Free coordinates | Inward (kip) | Outward (kip) | Inward (ms) | Outward (ms) |
|---|---:|---:|---:|---:|---:|
| Plain 48 | 13,775 | 2788.456 | 4067.922 | 90 | 91 |
| Plain 24 + three wavelet additions | 15,479 | 2715.063 | 4005.021 | 611 | 629 |
| Enriched 24 | 12,071 | 2693.201 | 3907.497 | 66 | 69 |
| Enriched 48 | 18,887 | 2693.051 | 3907.182 | 172 | 181 |
| Enriched 96 | 32,519 | 2692.874 | 3905.719 | 556 | 574 |
| Enriched 30 + fixed edge pair | 17,183 | 2692.877 | 3905.639 | 140 | 141 |
| **Enriched 36 + fixed edge pair** | **18,887** | **2692.861** | **3905.591** | **174** | **179** |
| Enriched 24 + two adaptive additions | 17,183 | 2692.877 | 3905.639 | 715 | 770 |
| Enriched 24 + four adaptive additions | 20,591 / 22,295 | 2692.854 | 3905.440 | 1546 | 1759 |
| Split 6/14 | 16,489 | 2692.687 | 3905.271 | 130 | 135 |
| Split 8/20 | 23,305 | 2692.685 | 3905.263 | 269 | 272 |

On these two drawings the adaptive calculation chose the *same space*
after two additions as the fixed order 30 choice. Finding it afresh
took five times as long. Order 36 with a fixed pair costs about as much
as enriched 48. The two inward timing ranges overlap at 171–178 ms.

### What made the research calculation fast?

All the rows above share a special assembly for the straight cylinder.
It separates the uniform meridian operators from the angular integrals,
uses reflection and cyclic symmetry, and factors real banded matrices.
A short Lanczos run estimates a shift. Cholesky must succeed at
\((1-10^{-7})\lambda_1\) and fail at \((1+10^{-7})\lambda_1\) in each
family. We also check the eigenvector residual. These checks concern
the first loss in the **retained** space.

The ordinary Tensyl path reproduced the plain 24, enriched 24 and
enriched 48 loads on both drawings to within 0.001 kip. On the prepared
inward drawing the median of three warm equilibrium and buckling calls
was 4.62 s for enriched 48. The same enrichment took 0.172 s here.
That speedup was present before adding a single wavelet. The research
implementation assumes equal cylindrical elements, two constant section
matrices, symmetric stock and axial compression.

A separate check uses the existing full-circle Cartesian Hermite
interpolation and sparse assembly, with a single tied end translation
and the same fixed-reference geometric stiffness. The usual drawing
predictor differentiates the entire tangent. Its boundary conditions
and prediction need the adapter in `local.py` for this comparison.

| Angular cells | Inward (kip) | Outward (kip) | Inward warm time (s) |
|---|---:|---:|---:|
| 36 | 2934.56 | 4229.42 | 2.85 |
| 60 | 2715.30 | 3998.27 | 7.32 |
| 84, finer panel spacing | 2702.98 | 3958.85 | 13.64 |
| 84, extra cells at edges | 2704.33 | 3931.87 | 14.02 |

Only one warm repeat was timed for each full-circle mesh. The outward
runs shared the machine with other checks. The much larger cost includes
a general sparse solve over the full circle. The two 84-cell results
also show how much the position of the nodes matters.

## Checks that changed the interpretation

**Nearly equal modes.** On outward Design 2, enriched 48 gives
6,235.342 and 6,235.354 kip in phase 3. The first radial shape is
almost orthogonal to the first split shape. It matches the *second*
one at 0.99966. The reverse match is 0.99961. The two modes changed
places. On inward Design 3 with a 6 × 0.325 in land, the failure was
different. Two wavelet additions left phase 0 first at 574.18 kip.
Allowing another six harmonics selected phase 3 immediately. The split
answer is 573.39 kip in phase 3.

**Edge balance.** On inward Design 1, two adaptive additions give
0.145496 in shortening and a midspan land-to-panel mean axial force ratio
of 2.30334. The relative root mean square differences around the ring
from the split calculation are 0.0127% in axial force and 0.237% in
hoop moment. At the edge itself the land minus panel jumps are still
+119.17 lbf/in in hoop force and −13.48 lbf in/in in hoop moment.
The small global load difference hides that local error.

The rounded functions keep all three slopes continuous through the edge.
A linear check at order 48 with independent in-plane slopes reduced the
same jumps to −0.0012 and +0.0091. That check shares radial slope and
uses one-sided bulk derivatives. Extending it to finite rotation requires
a consistent [common tangent plane](../theory/shell-energy.md#tangent-plane-at-a-change-of-section)
and its variation. I would resolve that issue before trusting a point
stress at a seam.

**Angular conditioning.** The first order-96 tests failed the weighted
orthogonality check on both faces for rounded and sharp edges. Much of
the polynomial was already in the Fourier series. Subtract its projection
before scaling the small remainder. That change recovered all four cases
without relaxing the check. Adding 16 Gauss points per smooth interval
changed the recovered order-96 nominal loads by less than 0.001 kip.
Order 144 to 192 changed them by 0.0015 and 0.013 kip.

**Meridian convergence.** For 12, 24, 48 and 72 elements, split 10/28
gave 2697.79, 2692.68, 2692.34 and 2692.33 kip inward. Outward it gave
3924.46, 3905.25, 3903.65 and 3903.57 kip. NASA's corresponding smeared
outward STAGS prediction is 4,077 kip. The roughly 4.25% gap survives.
Neither calculation is a test of the hardware.

**One rejected polynomial check.** On inward Design 3 with a 1 × 0.400 in
strip, split 14/44 failed the first-loss bracket twice, including with
extra integration points. The archive retains both failures. Split
10/28, 12/36 and 10/44 all gave 674.072 kip to three decimals. This
leaves the highest-degree check unresolved.


## Where a fixed choice breaks down

After choosing the order-36 edge pair, freeze it and try 24 new drawings.
Use all three designs with both rib placements. The four synthetic
combinations of width, gauge in inches and offset fraction are
(2.5, 0.275, 0.25), (5.5, 0.225, 0.75), (0.75, 0.360, 0.2) and
(8, 0.180, 1). Use the same 24-element comparison and allow **three**
additions in the adaptive run.

| Method | Median (%) | Worst (%) | Within 0.1% | Shape matches |
|---|---:|---:|---:|---:|
| Enriched 48 | 0.0163 | 17.666 | 16/24 | 20/24 |
| Enriched 36 + fixed edge pair | 0.0116 | 3.513 | 21/24 | 21/24 |
| Enriched 24 + three adaptive additions | 0.00390 | 0.352 | 22/24 | 22/24 |
| Enriched 96 | 0.00349 | 0.273 | 23/24 | 22/24 |
| Split 6/14 | 0.00090 | 0.234 | 23/24 | 22/24 |

The worst load comes from **outward Design 2 with an 8 in strip**.
Here the buckle lives mostly on the lands. Together they cover 7.1% of the
circumference but carry 94.7% of the squared radial displacement
of the split mode, sampled at the meridian nodes. Enriched 48 gives
4,541.80 kip. The fixed pair brings that to 3,995.50 kip. The adaptive
search gives 3,873.50 after three additions and 3,861.92 after seven.
Enriched 192 gives 3,861.14. Split 10/28 through 16/52 agree to 0.002 kip
near 3,859.91 on the same meridian. The four first family loads span
less than 0.015 kip at split 10/28. Naming one family as the only
possible buckle would give a false impression of separation.

Now hold split 10/28 fixed and refine along the barrel.

| Meridian elements | 24 | 48 | 72 | 96 | 144 | 192 |
|---|---:|---:|---:|---:|---:|---:|
| First load (kip) | 3859.91 | 3810.85 | 3798.31 | 3795.97 | 3795.06 | 3794.91 |

The angular comparison was sound on its stated mesh. That mesh still
overpredicted the finer result by 65 kip. I would check the lengthwise
shape and refine the meridian whenever the predicted mode concentrates
on the strip. The equivalent wall cannot resolve individual ribs, a
weld toe or yielding.

## How far into the panel?

Return to outward Design 2 with the 8 in strip. Give the bond independent
in-plane slopes and retain Fourier through order 36. Raising the polynomial
degree in the land from 6 to 12 barely changes the load difference from
split 10/28. It stays near 0.418%. Hold degree 6 in the land. Add degree 7
functions over the first eighth of the clear panel from each edge. The
difference drops to 0.00645%. The functions and their slopes go to zero
at the ends of their intervals.

Freeze that choice and repeat the 70 landed drawings at 24 meridian
elements. Each entry compares with split 10/28. We selected the length
after seeing the hardest drawing, so all 70 are development cases.

| Trial | Worst load difference | Within 0.1% | First radial shape matches |
| --- | ---: | ---: | ---: |
| Order 24 with compact polynomials | 0.21738% | 64/70 | 67/70 |
| Order 36 with compact polynomials | 0.00654% | 70/70 | 68/70 |
| Split 8/20 | 0.00139% | 70/70 | 70/70 |

The two order-36 shape misses involve nearly coincident loads in
different families. Keep both open until the complete mode counts and
subspaces agree. With 256 meridian elements on the wide outward Design 2,
order 36 gave 3,795.250 kip and split 12/36 gave 3,794.856 kip.
The load comparison uses the same energy and related polynomial
functions. It cannot check shell theory independently.

The calculation here uses Fourier plus local polynomials. Wavelets remain
an experiment. I would bring them back only if they beat polynomial
refinement on a partial land or a local buckle at equal accuracy,
including the cost of checking the answer.
The test driver `benchmarks/wavelet/peer.py` and the design review
`benchmarks/wavelet/REVIEW.md` give the cases and the remaining checks.

## Check the common solver

The same 0.300 and 0.325 in strips still fall on opposite sides of
2,680 kip when I refine the length and the circumference separately.
The 8 in strip on outward Design 2 needs four doublings along the
length before the same comparison passes.

| Six continuous strips | 24 elements (kip) | 96 elements (kip) | Result of the mesh check |
| --- | ---: | ---: | --- |
| Inward Design 1, 0.300 in | 2,672.198 | 2,671.858 | Below 2,680 kip |
| Inward Design 1, 0.325 in | 2,692.687 | 2,692.330 | Above 2,680 kip |
| Outward Design 2, 0.180 in, offset reversed | 3,860.157 | 3,796.359 | 3,795.231 kip at 384 elements |

Both load columns use order 36. On each of 24, 48 and 96 elements
I equilibrated the shell again at orders 24, 30 and 36, then searched
all four real phase families. I asked for two successive changes within
0.1% in first load and 0.5% in midspan meridian force per unit length
at the strip center and at 0.4 rad. The last two angular changes must
pass on each of the two finest meshes. The last two meridian changes
compare order 36 on both meshes. These are checks at specified points.
A peak stress or a local rib buckle needs its own check.

The [direct search](../user-guide/stability.md) bounds the first
multiplier separately on each mesh. For a prior load \(a\) and relative
tolerance \(e\), the complete new interval must fit inside
\([a/(1+e),a/(1-e)]\). If the lower test load is \(L\) and the
successful shift for one family is \(b\), then

$$
 K + L G = L(G-bK) + (1+Lb)K .
$$

Both terms are positive definite when \(1+Lb>0\) and \(K\) is positive
definite. Check every family. One admissible compressive mode supplies
the upper bound. This argument applies to the symmetric linear pencil.

On the wide strip, removing constrained slots from the band height
brought the 192-element estimate down from 1,160,927,424 bytes to
1,070,918,400 bytes. The 192-element search gave 3,795.299 kip.
This last change passed. The preceding change from 48 to 96 elements
missed the load tolerance. Doubling to 384 with both components of
each real phase pair needs 2,136,288,000 bytes for the bands, above
the 1 GiB limit. The iterative search supplies no lower bound.

### When a reflection supplies the other real mode

Reflect the cylinder in the plane through a strip center. Axial and
radial displacement keep their signs and circumferential displacement
reverses. For the mirror-symmetric axial test, rotation by one sector
\(C\) and reflection \(R\) preserve the elastic and geometric work.
In phase \(k\) of \(m\) repeats, put \(\alpha=2\pi k/m\). Then
\(RCR=C^{-1}\) and \(C+C^{-1}=2\cos(\alpha)I\). When
\(\sin(\alpha)\ne 0\), the map

$$
 J=\frac{C-\cos(\alpha)I}{\sin(\alpha)}
$$

satisfies \(J^2=-I\) and \(RJ=-JR\). A mode of either reflection
parity therefore has an independent partner with the same load in the
other parity. I solve one parity in phases 1 and 2 and count each mode
twice. In phases 0 and 3 the denominator vanishes and I keep both
parities in the search.

The experimental reduction checks the two sections for shear coupling,
the repeated strips and their selected details for symmetry, the
restraints for compatibility and the equilibrated field through its
second angular derivative. A change in just one panel detail restores
the full pair. A failed check of the actual preload stops the reduction.
At 384 elements the largest band estimate is now 572,436,480 bytes.
The new first load differs from the 192-element value by 0.068 kip.
The checks at the strip center and 0.4 rad also passed. The band budget
excludes the rest of the process memory.

With a single strip there is no second sector to generate a partner.
I split the full circle into two reflection parities and search **both**.
The constant axial and radial terms belong to the even problem. Constant
hoop motion belongs to the odd problem. The two free dimensions must add
to the original count. If the minimum Rayleigh values are \(a_+, a_-\)
and the tested lower shifts are \(b_+, b_-\), the lower shift for the
whole circle is \(\min(b_+,b_-)\) and the first value is
\(\min(a_+,a_-)\). The two minima need not come from the same parity.

Widening one of six lands leaves a mirror through that land and the
opposite one. I check the reflected centers, widths, section matrices
and quadrature before pairing separate strips. Shared edges or detail
cells on this drawing keep the full circle. For a first-load search,
a positive even load \(P_+\) also supplies a test of the entire odd
space. If both \(K_-\) and \(K_- + P_+ G_-\) are positive definite,
every intermediate load has positive work there. Otherwise I solve
for the odd minimum too. The independent group check still extracts
modes from the unrestricted circle, including any near tie.

For a pair of reflected integration points, let \(D\) reverse the
hoop components and the first angular derivatives. Each parity has
physical variations \(v\) and \(\pm Dv\). Their combined quadratic work
uses \(H_1+D^T H_2 D\), where each Hessian includes its own weight.
An integration point on the mirror enters once.

On a repeated cylinder I pair points modulo the sector angle. Advancing
one sector changes the alternating field's sign and rotates the two
real components of a conjugate pair. Both transformations preserve
their summed work. This lets all phases reuse the same weighted
Hessians. Each phase still supplies its own angular field. In the
periodic and alternating problems I test both parities, with the
constant suppressed in the alternating problem. When the physical
blocks exceed the cache budget I integrate the complete sector in
chunks for each parity.

The tests for two, three and six repeats and the full-circle tests
compare the resulting actions on every free coordinate and check the
first load against a dense calculation. A separate inertia count and
mode comparison still use the whole circle.

The sharp-strip search uses up to twelve Lanczos steps in the unloaded
elastic metric to propose its first shift. A successful shifted Cholesky
factorization must put the shift below the spectrum. If it fails, the
search backs off. The final bound gets a fresh factorization and the
residual uses the original pencil. The split full-circle comparison
uses the same procedure.

### What if the residual stops falling?

On a very fine meridian, bending forces at adjacent nodes can nearly
cancel. If the residual misses its tolerance, sum the rows of \(Gv\)
and \(Kv\) with [Neumaier compensation](https://doi.org/10.1002/zamm.19740540106).
For an approximate reciprocal \(\theta\) in \(Gv=\theta Kv\), use
the positive factor already available at \(s<\theta\) to solve

\[
 (G-sK)d=Gv-\theta Kv.
\]

Then \(v-d=(\theta-s)(G-sK)^{-1}Kv\), one step of inverse iteration.
Normalize again, recompute the quotient and residual in the original
pencil and factor the new lower shift. An accurate vector in a higher
family can still miss the first buckle.

### Where the extra slopes belong

In the [linear shell energy](../theory/shell-energy.md) a bonded
cylindrical strip shares displacement and normal rotation with the panel.
The in-plane strains can jump as the section changes. Two cubic Hermite
functions vanish at both edges and carry the independent angular slopes
inside the strip. I exclude both functions from radial displacement
and its meridian derivative. This is a small-rotation condition on a
continuous longitudinal strip. The taper and the short pads in the
experiment retain continuous slopes.

When two strips meet along the same generator there is room for one
difference between the two in-plane slopes. The strip that starts at
the joint carries that difference. Both strips keep their interior
polynomials. Ask for either strip by name at the joint. There is no
intervening panel and hence no acreage reading there. A positive
overlap still needs a drawing that specifies the combined section.

For a compact interval use \(0\le t\le1\) and clamp the value and first
derivative at both ends. Twice integrating a curvature \(c\) from the
left gives the right end conditions

$$
 \int_0^1 c(t)\,dt=0,\qquad \int_0^1(1-t)c(t)\,dt=0 .
$$

A polynomial of degree \(p\) therefore has \(p-3\) free curvatures,
the shifted Legendre polynomials of degrees 2 through \(p-2\).
On two halves start with all \(2(p-1)\) curvature coordinates.
Remove their projection onto the \(p-1\) whole-interval polynomials,
including the constant and linear terms. Integrate the remaining
\(p-1\) orthonormal directions twice, carrying value and slope across
the midpoint. For a cubic these two details alone supply the midpoint
value and slope. The tests compare the child field, both derivatives,
bending work and a distributed load through degree 20.

The experimental field retains the harmonics and the edge functions,
then fits these polynomials with a weighted QR factorization. The
in-plane slopes stay in a separate block. The integration rule splits
at every polynomial break and physical edge. The taper checks this
transfer against a dense full circle. With a cubic detail active, the
relative error in the first reciprocal was below \(2\times10^{-12}\)
in both taper directions.

### Does the finite strip balance?

I solved a separate nonlinear cylinder with the [bond correction
between nodes](../theory/shell-energy.md#how-to-keep-the-plane-between-nodes).
The cylinder has a 1 m radius, a 2 m length, a clamped start and
no pressure. The panel is 6 mm thick. Each 200 mm wide land is
10 mm thick. Both materials have \(E=70\) GPa and zero Poisson ratio.

For the first test I centered six lands on the panel datum and pulled
the planar end with 200 kN. The panel and lands
can take a uniform axial stretch \(\lambda\). With axial thermal expansion
only, the force on the original cross section is

\[
 F=E\lambda\sum_i A_i\left[\frac{\lambda^2-1}{2}-\alpha_i\Delta T\right].
\]

Here \(A_i\) is the axial area of panel or land. The axial expansion
coefficients are 23 and 12 microstrain per kelvin respectively. I got
0.134443 mm extension at constant temperature and 0.850405 mm after
heating by 18 K. The force from the formula agreed within 0.001 N.

When both materials can expand around the hoop as well, the clamped
cut restrains that expansion. The simple formula then misses as much
as 879 N. The end motion on 16 elements was 0.849814 mm.

I moved the land center outward by 2 mm and tested a 90 kN m torque
on six lands and a 90 kN m bending moment on one land. The external
moments use the displaced lever arms. The opposing support moments
balanced within two parts in a hundred million on the tested meshes.
Doubling from two to four elements changed the first radial harmonic
in bending by almost 1%. A small residual alone would have missed it.

I also compared the [transmitted forces and couples](../theory/shell-energy.md#what-work-crosses-the-seam)
over 200 mm of each edge at nine stations. The largest difference
between the two force vectors on the heated cylinder with hoop
expansion fell from 3,417 N/m at order 12 on 16 elements to
1.29 N/m at order 48 on 128 elements. It occurred 213 mm from
the clamp. At degree ten in twist and bending the largest differences
were 0.30 and 0.28 N/m, both 213 mm from the loaded end. In twist
the radial component differed by nearly 5%. Raising the degree
brought that below 1%, but at the same edge the signed difference
went from +0.047 to −0.029 to +0.034 N/m at degrees 12, 14 and
16. The smaller component remains unresolved. Check the component
needed for design.

When a line force acts at the edge, compare the difference of
the two readings with that force. I applied +5,000 N/m axially
along one edge of each of six lands. The start reaction was
−60 kN. The largest local imbalance fell from 507 N/m on four
elements to less than 0.17 N/m on 64 elements.

These are static equilibria and physical averages. They give no
point value at a singular end or bound on the first unstable mode.
See `benchmarks/wavelet/finite.py` and `benchmarks/wavelet/seam.py`
for the reference calculation.

### Does the loaded cut see its current area?

I put +100 kPa on the same six-land cylinder with the 2 mm offset
and pressure acting on the datum. The clamped end kept its original
radius. The free cut expanded from an area of π m² to 3.143138 m².
Its cap carried +314,313.83 N. At −20 kPa the cap carried
−62,825.59 N and the cylinder shortened by 0.042426 mm.
Pressure is positive from inside. On this closed surface the two
caps and the wall together exert zero net axial force.

The [pressure potential](../theory/shell-energy.md) accounts for
the moving caps. Independently integrating normal virtual motion
on the wall and both caps gave the same work to within three parts
in ten billion of the free cap work. See
`benchmarks/wavelet/pressure.py` for the two integration rules,
the pressure reversal and the combined torque and pressure tests.
This comparison applies to the finite cylinder reference only.

### Can the ring transmit the same actions?

A free, closed vessel needs one axial coordinate held still so the
calculation has a unique answer. The reaction there should vanish.
With three lands on the cylinder and pressure at −20 or +80 kPa, the
reaction and the two ring imbalances stayed below 10 µN. The shared
nodes and the explicit rings gave the same forces and moments within
the tolerances in `tests/test_shell_equivalence.py`. The comparison
also covers a heated barrel under bending, torque and axial pull.

The partly filled tank makes a different check. At a fixed level of
7/6 m the calculation gave 3.142921 m³ of liquid. At 900 kg/m³ and
9.81 m/s² the support carried 27.749 kN. Raising or lowering the gas
pressure in the adjacent cavity by 5 kPa reversed the pressure on the
common dome. The pressure tangent agreed with two differences of
applied force within one part per million. These tests use the
continuous slope transition at each land edge. The separate sharp
bond calculation above covers a straight cylinder.

If you rotate a short doubler, the local polynomials move with it.
Even a small rotation can change which polynomial the QR factorization
chooses first. Before differencing two neighboring drawings I align the
local functions by their overlap and carry the forces back by virtual
work. On a clamped cylinder with a closed far end pulled by 200 kN,
the direct and adjoint changes of axial resultant with doubler span and
angle agreed with fresh solves within 0.02% on both assemblies. The
probe stayed in the doubler. A moving edge crossing a fixed probe can
change the section there discontinuously.

### When several edge angles almost coincide

On a curved generator a fixed physical width can put the edge angles
at the middle and end stations close together. Subtracting global
Bernoulli polynomials then lost accuracy in the full-circle projection.
For the experimental rounded bond I use an equivalent basis. Each
piece of the third and fourth Bernoulli polynomials is at most quartic.
Its fourth derivative is the same on every interval. On \([a,b]\)
subtract a common multiple of \((\theta-a)^2(\theta-b)^2\) to remove
that fourth derivative. The remainder is a cubic with the original
end values and slopes. Periodic Hermite interpolation reproduces it.
The constant already belongs to the Fourier field, leaving room for
the one quartic coefficient. A nonzero phase cancels that coefficient.
The rounded slope functions stay in the field. Version 3 of the compact
record identifies these coordinates. Version 2 replays the earlier ones.

The circular arc also required scaling both bands by the same inverse
square roots of the elastic diagonal before checking the shifted
factors. The original first-load test and the dense residual limits
still apply. The arc, both frusta and the truncated ellipsoidal head
all passed. Across the four detailed cases the largest relative
differences were \(1.61\times10^{-9}\) in preload measured in the
elastic norm and \(5.78\times10^{-10}\) in first reciprocal load.
The largest reconstructed mode residual was \(1.05\times10^{-9}\).
The independent rule wraps both strip limits through zero on the
head. These comparisons cover four meridian elements and a rounded
edge. They leave the pole and sharp curved bond open.

### A land with a moving center or width

An angular function on a taper changes even at fixed azimuth. Write
\(c(s)\) for the center, \(a(s)=w(s)/r(s)\) for the angular span
and \(t=1/2+(\theta-c)/a\) inside the land. Differentiating
\(a(t-1/2)=\theta-c\) with respect to arc length gives

\[
t_s=-\frac{c_s+a_s(t-1/2)}a,\qquad
t_{ss}=-\frac{c_{ss}+a_{ss}(t-1/2)+2a_s t_s}a,\qquad
t_{s\theta}=-\frac{a_s}{a^2}.
\]

Use these derivatives in the product of the meridian amplitude and
the local polynomial. A polynomial clamped on both sides has zero
value and slope at a moving edge. Its curvature can still jump.
Take the one-sided limit on the requested material.

In `benchmarks/wavelet/moving.py` a single fixed angular support
gave 0.118% less work on an open ellipsoidal head than one that
followed the land. Fixing the support separately at each node reduced
the difference to 0.027%. Both fixed trials integrate over the actual
material. These linear comparisons measure compliance on the same
mesh. They give no buckling or seam stress tolerance. A strip of
fixed physical width needs a defined termination before the pole.

### What happens at a smooth pole?

On a sphere of radius 1.5 m I stopped the six strips at the quarter
points on the meridian. The local displacement continues past each
strip. Its value and slope vanish at the start of the Fourier cap.
Only the regular harmonics continue to the axis. The test uses the
Cartesian limits in `system/fourier.py` for those harmonics.

Under +100 kPa, shrinking both caps from one eighth to one sixteenth
of the meridian changed the polar diameter by less than 0.000001 µm
at order 24. Raising the angular order from 24 to 72 on the same
128 elements reduced the increase in diameter from 231.338 to
230.199 µm. Always check the two effects separately.

For the uniform sphere the [shell energy](../theory/shell-energy.md)
gives equal strains \(d/R\) and changes of curvature \(d/R^2\)
under a uniform outward displacement \(d\). Balancing both terms
against the pressure work gives

\[
d=\frac{pR^2(1-\nu)}{2Et\,[1+t^2/(12R^2)]}.
\]

The linear check in `tests/test_moving_support.py` recovers this
result for internal and external pressure. It gives no stability
bound for external pressure.

### When harmonics already represent almost all of an edge function

At high order the subtraction used to project a Bernoulli edge function
off the harmonics can lose the small field that remains. The periodic
preload passed a projection check through order 192 while the phase 1
trial failed at 144 and 192. More quadrature points left the error in
place. Keep every requested column and evaluate the remainder directly.

For position \(x\) in periods from the edge, put \(z=\exp(2\pi i x)\)
and let \(m\) be the first term to keep. The
[Bernoulli series](https://dlmf.nist.gov/24.8#i) for \(B_4/4!\) and
its first three derivatives use powers \(p=4,3,2,1\). Rescaling the
[Lerch integral](https://dlmf.nist.gov/25.14.E5) gives, off the edge,

$$
\sum_{j=m}^\infty \frac{z^j}{j^p}
=\frac{z^m}{m^p(p-1)!}
\int_0^\infty\frac{t^{p-1}e^{-t}}{1-z e^{-t/m}}\,dt .
$$

I use 64 Gauss–Laguerre points away from the edge. Within \(0.6/m\)
periods of it, I integrate the local series of
\(1+2\sum_{j=1}^{m-1}\cos(2\pi j x)\), the fourth derivative of the
remainder between edges. The third derivative has limits \(+1/2\)
on the left and \(-1/2\) on the right. The sharp trial uses this
evaluation from cutoff 96. A missing harmonic in the selected phase
ends the subtraction. The saved basis records how many terms it removed.

On the four-element nominal cylinder I tested all four real phases at
orders 36, 96, 144 and 192 with both quadrature rules. All 32 constrained
elastic bands factored. After scaling to unit diagonal, the largest
relative displacement error in a prescribed random solve was
\(1.21\times10^{-13}\). This checks the representation on that mesh.
It gives no estimate of the remaining error in a buckling load.

### What the 70 drawings establish

With the parent functions alone, the common solver recovered the
0.00654% worst load difference and 68 individual radial matches.
The two changes of first mode occur on wide strips with reversed
offsets. The experimental group search now counts real modes below
a gap in each phase and extracts one more mode above it. The groups
contain 12 and 7 real modes on the two drawings. Across all 70 drawings
the counts agree with split 10/28 and the smallest squared principal
cosine of the radial subspaces is 0.99999576. Two split counts needed
elastic block scaling at the same shift. The usual prediction still
returns one governing vector.

At 2,680 kip the constrained tangent has two negative directions for
the 0.300 in gauge, both in phase zero, and none for the 0.325 in gauge.
The counts agree at 24 and 96 elements. These signs concern the
fixed-reference pencil on those meshes.

On one narrow strip the higher-degree split calculation failed to
bracket first loss. I retained the polynomials and scaled their values,
slopes and curvatures together by QR. The first load at degrees 12/36
and 14/40 was 686.145 kip, with nine real directions below 689.785 kip
in both runs. A graded full circle with 252 angular cells gave 686.243
kip against 686.145 kip for split 10/28. The independent full-circle
check of the mode group remains open.

I tried a cheaper start on the six Design 3 drawings where order 24
had missed the load tolerance. The benchmark checks against orders
42 and 48 with degree 8 in the strip, degree 9 in the panels and a
full level of details. Both checks include a fresh equilibrium and
all phases. They rejected order 24 on all six and accepted order 30.
The largest remaining load difference was 0.0231%. The checks took
about 90% of the time. On a separate single strip under tension,
torsion and bending, refining along the length also reduced the jumps
in hoop force and moment that persisted with angular refinement alone.

The prescribed force is −1,000 kip, with zero pressure and cap thrust.
The applied pair already puts +1,000 kip at the clamped start, so the
remaining support residual is nearly zero. The total transmitted
force there is +1,000 kip. The integral of \(N_{11}\) at midspan missed
−1,000 kip by more than 0.001 kip on seven drawings. All seven passed
that check at 48 elements.

A separate cylinder calculation differentiates the deformed tangents
and normal in physical coordinates and uses seven axial Gauss points.
It shares section stiffness, restraints and the sector eigensolver.
Its first loads were 2,692.681 kip inward, 3,905.251 kip outward and
3,859.909 kip on the wide strip at 24 elements. The outward Design 1
comparison with 4,077 kip for smeared STAGS and 3,329 kip for the
detailed drawing remains open. These loads compare models and cannot
establish an allowable.

### When does the lengthwise mesh matter?

On six of the 70 development drawings the first load changed by more
than 0.1% after the 24-element angular check. The two most demanding
were the Design 2 cylinders with 8 in lands, a 0.180 in gauge and the
offset reversed. On the inward cylinder the load fell by 83.16 kip.
On the outward cylinder it fell by 64.93 kip.

![Loads fall with meridian refinement on Design 2. On Design 1 a single mean axial force changes the governing load substantially.](../assets/validation/land-resolution.svg)

I started with orders 24, 30 and 36, then doubled the meridian count.
At each step I solved the preload again. Require two successive changes
within 0.1% for load and 0.5% for the midspan land and panel \(N_{11}\)
and pickup. Check the angular changes separately on each of the last
two meshes. The start force and the midspan integral must also balance
to one part per million of the applied thrust.

| Final elements | Highest order | Drawings |
| ---: | ---: | ---: |
| 96 | 36 | 60 |
| 96 | 42 | 4 |
| 192 | 36 | 4 |
| 384 | 36 | 2 |

The four order-42 drawings all belong to Design 3. On those drawings
the changes along the length passed while the order-24 to order-30
comparison failed. With a fixed order limit the calculation spent its
remaining budget on smaller elements. Three reached the limit and one
lost a lower bound. The automatic retry applied order 42 on the same
three meshes and checked the two latest angular changes again.
All four passed. These are checks of a load and specified readings.
Repeat the group comparison separately for a claim about mode shapes.

I repeated the 70 comparisons in a different order. Test the length at
order 36 first. Once two length changes pass, solve orders 24 and 30 on
each of the last two meshes. If an angular check fails, repeat the
length test at the next order. This took 510 solves against 666 for
the earlier successful runs. The final meshes, order, pickup and both
force readings agreed on every drawing. The largest load change was
less than a millionth of a kip.

### Can two similar peak forces hide a change?

On inward Design 1, the minimum panel force at 24 elements was
−1,434.87 lbf/in, one element from a cut. At 48 elements the minimum
was −1,431.88 lbf/in at a cut beside the weld. The minima differ by
0.21%, but the coarse mesh gave only −1,372.63 lbf/in at the second
station. The difference there is 4.13% of the larger peak magnitude.

I check both fields at both locations and again wherever halving the
reporting spacing puts the minimum. At 384 elements the last changes
on inward Design 1 were still 1.21% on the land and 1.47% in the
panel. Both exceed the 0.5% target. The midspan checks above give
no basis for quoting a peak at the end of this seam.

For the section average I kept the pressure and cap thrust at zero,
integrated the axial force on both cuts and compared with the applied
−1,000 kip. The start reaction including the applied pair was
+1,000 kip. With shorter elements at both ends, 192 elements inward
and 384 outward brought the cut imbalance below 1 lbf. The mean
land force at the start was −3,138.82 lbf/in inward and −3,122.21
lbf/in outward. Both means, the panel means and pickup changed by
less than 0.16% in the final comparisons. Raising the two local degrees
together still changed the point force at the corner by over 4%.

### Could the polynomial degrees hide a lower load?

After the length and harmonic checks, keep the final meridian and
order fixed. Raise the degree twice on the land, twice on the panel,
then both together. Shorten and lengthen the panel support by one
quarter. Rebalance each time and bound the first load across all
four phases. Check the midspan forces, pickup and reaction again.

All 70 drawings passed those seven checks at land degree 6 and panel
degree 7, with a reach of one eighth of the clear panel capped at
π/24 rad. The largest load change was 0.0318% on the inward 8 in
strip of Design 2 with the offset reversed. The longer support
caused that change. Raising the land degree alone moved the result
by at most 0.00318%.

These checks cost 490 more solves. They cover the first load and
the specified readings. A separate comparison of the mode groups
still has to establish which shapes buckle together. When a local
change fails, the experimental selector increases the degree and
repeats the mesh comparisons. The work limits include the rejected
trials. Read the accepted field from `selection.accepted` because
the last solve tests a different support.

### What can explain the outward difference?

On Design 1 the outward load went from 3,905.268 kip at 24 elements to
3,903.570 kip at 96. The shortfall from 4,077 kip is still **4.25%**.
[Thornburgh and Hilburger, sections 2 and 6 and Table 6.2](https://ntrs.nasa.gov/api/citations/20110004012/downloads/20110004012.pdf)
hold the outer skin radius fixed and reflect both the stiffeners and
weld lands. I checked the two section matrices by integrating the skin,
webs and solid strip about the skin middle surface. Reflection reversed
the coupling signs. The 48-element split calculation gave a land pickup
of 2.287 and an axial force of −3,225 lbf/in at the land center at
midspan under −1,000 kip.

I then changed one part of the geometric work at a time. Averaging the
axial force separately in the land and panel changed the load by only
7.1 kip. Taking one mean across both moved the load to 4,404.8 kip
and changed the first phase from 0 to 2. Both tests preserved total
thrust. Only the second changed how much of it the land carried.

These altered stress fields are sensitivity tests. The report gives
no matching axial force field for a direct comparison. Comparing the
load share and the geometric work on the same mode would help distinguish
a difference in prestress from a difference in the stability calculation.
I also tested the effect of requiring the same in-plane slope on
both sides of a land. On 48 elements that raised the outward load by
36.06 kip with degree 4 on the land and 10 on the panel, and by
3.02 kip at degrees 12 and 36. Exchanging the two prestresses shifted
the outward result by less than 0.24 kip in each test. This isolates a
sensitivity to the allowed buckling shape. The 4.25% gap remains open.

### Where does the land start?

A change of half the skin thickness accounts for nearly all the
outward difference on **three** designs. It also makes every inward
comparison worse. Check the actual section before using a published
load as a target.

Let \(z=0\) be the skin middle, positive outward. Let \(t\) be the
skin thickness and \(g=0.325\) in the land thickness. The land replaces
the panel across a 4 in width. For exterior ribs the flush strip
occupies \([-t/2,g-t/2]\). I also tested \([0,g]\) and
\([t/2,g+t/2]\). The two changes move the stock while the panel,
skin radius, end shortening constraint and applied load stay fixed.
They change both the coupling and the bending stiffness about the
skin middle. Translating the reference surface of the entire wall
would be a different operation.

| Ribs and design | Flush, kip | Starts at skin middle, kip | Starts at opposite face, kip | Published smeared with lands, kip |
| --- | ---: | ---: | ---: | ---: |
| Outward 1 | 3,903.57 | 4,073.88 | 4,228.99 | 4,077 |
| Outward 2 | 6,232.05 | 6,531.72 | 6,735.81 | 6,532 |
| Outward 3 | 860.37 | 887.04 | 914.41 | 888 |
| Inward 1 | 2,692.33 | 2,613.71 | 2,543.25 | 2,693 |
| Inward 2 | 4,323.88 | 4,160.90 | 4,003.18 | 4,326 |
| Inward 3 | 597.96 | 592.18 | 588.57 | 599 |

For the inward controls I reversed the signs of both limits and the
rib offsets. All 18 calculations passed two changes along the length,
two angular changes on each of the last two meshes and the signed
force check. Each finished on 96 elements.

The published column comes from [NASA/TM-2010-216876, Tables 2.1 and
6.2](https://ntrs.nasa.gov/citations/20110004012). Section 6 describes
reflection to the outside. The report supplies no input record confirming
a land centered at \(+g/2\). The middle column is a sensitivity test
suggested by the observed difference. Keep the flush drawing for the
original comparison. The position of the stock in the STAGS model
needs confirmation before attributing the difference to that offset.

### Does a separate spatial shell agree?

The first split comparison shared the meridian elements with Tensyl.
I repeated the calculation with a two-dimensional spline mesh. It uses
its own section integration, end constraints, first and second changes of
the surface metric and curvature, sparse assembly and eigensolve.
Both calculations assume the same [thin shell energy](../theory/shell-energy.md).
The check can reveal errors in implementing those assumptions. It cannot
determine which drawing was supplied to STAGS.

Before looking for a buckle, compare the six midspan section actions
on the same physical points. For all four drawings the RMS difference
in axial force per unit width was below one millionth of its RMS value.
The start cut carried +1,000 kip and the midspan integral was −1,000 kip
within 0.001 kip. Pressure and cap thrust were zero.

| Drawing | Fourier plus local polynomials, kip | Spatial splines, kip | Real modes in the first group |
| --- | ---: | ---: | ---: |
| Inward 1, flush | 2,692.330 | 2,692.323 | 2 |
| Outward 1, flush | 3,903.570 | 3,903.548 | 12 |
| Outward 1, starts at skin middle | 4,073.882 | 4,073.862 | 12 |
| Outward 2, 8 in reversed strip | 3,795.231 | 3,794.842 | 12 |

The least squared cosine between the radial subspaces exceeded 0.99999.
Each comparison counted both members of a conjugate pair and included
one further mode per phase above the group. The largest load difference
was 0.011% or less. These checks cover four straight cylinders at zero
pressure. They do not settle nonlinear collapse, weld toe stress or
the choice of datum in the published exterior model.

### Which buckles travel together along the cylinder?

Two adjacent loads \(a\le b\) share a group if their relative windows
overlap, \(b(1-\epsilon)\le a(1+\epsilon)\). Start with a bracket
for the first load on each mesh. When the first windows overlap,
take the greater upper load times \((1+\epsilon)/(1-\epsilon)\).
Count the negative directions at that load in every family on both
meshes. If a new member extends the window, repeat the counts out to
its limit. Include the residual uncertainty when extending the load.
Keep one further mode in each phase. A change in multiplicity or a
missing count leaves the comparison open.

With \(\epsilon=0.001\) the wide strip failed this comparison from
24 to 48 and from 48 to 96 elements. The first windows were disjoint.
From 96 to 192 and again from 192 to 384 I found 12 real directions.
I compared the radial subspaces with four Gauss points on every
common meridian interval and a separate angular rule. The least
squared cosines were 0.99998359 and 0.99999993, respectively.

I repeated the full group comparison on the last two lengthwise
meshes of all 70 development drawings. I kept the accepted angular
order on both meshes, including order 42 on four Design 3 drawings.
Every phase count agreed. The least squared radial cosine was
0.99999149. These separate searches check the last lengthwise change.
The faster first-load test alone gives no information about a
neighboring mode.

For displacement \(u\), the axial half-wave is
\(\pi\sqrt{\int |u|^2\,dA/\int |u_{,s}|^2\,dA}\).
It was 7.794 to 7.798 in on the finest wide strip, against 31.86 to
34.32 in for the two inward nominal modes on 48 elements. I also
integrated the full elastic work and the term
\(\int\kappa^T D\kappa\,dA\) on the same physical rule. The latter
reached 1.092 for unit elastic work on the wide strip. The membrane
and bending coupling term can be negative, so the bending term alone
is not a percentage of total work.

### Which detail should I try next?

A stiff candidate can leave a large force residual but contribute
little motion. I test how much elastic work a group can add after
the retained coordinates readjust. Write the enlarged elastic
stiffness in retained and added coordinates as
\(\bigl[\begin{smallmatrix}A&B\\ B^T&D\end{smallmatrix}\bigr]\)
and the residual as \((r_0,r_1)\). Eliminating the first row gives

$$
 S=D-B^TA^{-1}B,\qquad d=r_1-B^TA^{-1}r_0,\qquad
 \eta^2=d^TS^{-1}d .
$$

This is the increase in residual work over the retained solve. The
experiment normalizes the preload by the square root of external work
and each mode to unit elastic energy. For a linear reading \(c^Tq\)
it solves \(Kz=c\) and compares \(z^Tr\) with the measured change.
Both elastic factors must be positive. The indicator ranks trials.
It cannot detect every lower buckle or bound the first load.

On three four-element drawings the highest score went to the next
six orders. Those trials also produced the largest load change in
the exhaustive search. Each calibration used a full candidate solve
and checked the axial force per length at the center of the strip.
This verifies a calculation on small meshes. Its cost would defeat
the purpose of screening in a design sweep.

### When just one strip changes

I gave each strip a separate name and solved the whole circle twice.
One calculation uses harmonics with compact polynomials. The other
uses a separate angular polynomial on every strip and panel. Both
carry the same end load, release the in-plane slopes at the strip
edges and retain one axial translation at the loaded cut.

For an inward Design 1 cylinder with a single 0.75 in strip, split
8/20 gave 2,997.435 kip on 24 elements. With six such strips and the
third widened to 1.25 in it gave 2,985.871 kip. In each case I counted
one real mode in the first group. I also integrated squared displacement
on each strip for modes normalized to unit elastic work. This gives a
local check that can find a change hidden by the rest of the cylinder.
Order 12 on the single strip missed the load by just 0.039% but the
strip motion by 5.55%. At order 18 the differences in strip motion
were 0.159% on the single strip and at most 0.213% with six strips.

### Time for one fixed solution

The trial remains experimental. Over 20 interleaved warm passes on an
M5 Pro using one thread, the median fixed calculation took 337 ms
inward and 349 ms outward with reflection and separated meridian
work. Keeping both components took 670 and 667 ms. Split 6/14 took
132 and 134 ms on those drawings.

On the single strip the common solver took 549 ms against 286 ms
for split 4/10. With one altered strip it took 5.85 s against 347 ms.
That last common process peaked at 2,429 MiB. The band estimate
accounts for two matrices and a factor. Allow additional memory
for the preload and the angular products.

These timings exclude independent mesh checks. A faster
checked answer from selective wavelets has yet to be demonstrated.

I repeated the comparison after changing the assembly and initial shift.
The smaller field uses cubic stock, no panel bubbles and order 18, or
17 on the single strip. The nominal warm medians fell to 100 and 97 ms.
Split 4/9 passed on both and took 79 and 93 ms. On the single strip the
smaller field took 160 ms against 167 ms for split 4/9. Its 95% paired
time ratio interval was 0.82–1.11. With one strip widened it took
1,087 ms against 365 ms for split 4/10.

I repeated the same test after reusing the unit-resultant gradients
and checking the mirror on the altered cylinder. The single-strip
median was **85 ms against 127 ms** for split 4/9. The paired 95%
interval for the time ratio was 0.66–0.75. Split remained faster on
both nominal cylinders and on the altered drawing. The common solver
used more memory on all four. The warm nominal medians including the
two wider angular checks below were 341 ms inward and 342 ms outward.

Sharing the reflected geometric work across phases brought both
nominal medians with the wider checks to **273 ms on 24 elements**.
On the fixed comparison the nominal medians were within 3% of
the fastest passing split calculation. Only the single narrow land
cleared the 10% timing margin. With one land widened, the common
calculation took 368 ms against 249 ms for split 4/10.

Across the 70 development drawings the smaller order-18 field passed
the load tolerance on only 40. On outward Design 2 with an 8 in strip
and reversed offset it overpredicted first loss by nearly 20%. Check
the enlarged space before using a fast result. The full timing records
and failed comparisons are in `benchmarks/wavelet/EVIDENCE.md`.

I tested each proposed first load after solving for equilibrium again
at orders 24 and 36. Both larger fields caught every missed load.
On 35 drawings the smaller calculation passed both checks, including
pickup, shortening, section force and reaction. Another 28 required a
direct search at order 36. Seven still needed a finer meridian for
section force. An angular load check alone cannot clear those seven.

The earlier assembly took 377 ms for each nominal case with both checks on
24 elements. For every rejected trial I tested order 36 against orders
42 and 48 with higher polynomial degrees. All 28 passed on the original
mesh. All seven with poor section balance passed on 48 elements. These
are comparisons on the indicated meshes. A separate check along the
length still matters, especially on the wide strip.

### When can four compression cases share one search?

If the drawing, supports and material stay fixed, scaling the axial
pair by a positive number scales the linear preload and its geometric
stiffness by the same number. Divide both bounds of the load multiplier
by that number. Use the same relative tests on forces and motion.

For 1,000, 2,000, 2,680 and 3,000 kip on each of four inward Design 1
drawings, the shared calculation gave the same decisions as independent
searches. Twenty warm groups of four took a median of **8.34 s against
33.31 s** on one thread, including the mesh, order, degree and reach
checks. Peak process memory on fresh starts was 1.61 GiB against
1.55 GiB. A change of gauge, pressure, thermal load or restraint needs
its own equilibrium. This speedup applies to proportional linear
compression only.

## Reproduce the comparison

Run from a checkout with the shell solver. The original sector experiment
used `ea3e16f`. The benchmark code, tests and results travel together.
Each command prints JSON Lines. The archived rows live in
`benchmarks/wavelet/results/` with the suite name as the filename.
Use `review` to recalculate the tables and check the archive.

```bash
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
for suite in matrix push audit choices reuse holdout wide axial speed repeat
do
    uv run --extra solver python -m benchmarks.wavelet.study "$suite" > "/tmp/$suite.jsonl"
done
uv run --extra solver python -m benchmarks.wavelet.production
uv run --extra solver python -m benchmarks.wavelet.local
uv run --extra solver python -m benchmarks.wavelet.cluster
uv run --extra solver python -m benchmarks.wavelet.review
uv run --extra solver python -m benchmarks.wavelet.peer sweep
uv run --extra solver python -m benchmarks.wavelet.integration sweep
uv run --extra solver python -m benchmarks.wavelet.windows sweep
uv run --extra solver python -m benchmarks.wavelet.fallback
uv run --extra solver python -m benchmarks.wavelet.length
uv run --extra solver python -m benchmarks.wavelet.length remaining
uv run --extra solver python -m benchmarks.wavelet.length retry
uv run --extra solver python -m benchmarks.wavelet.spatial_check
uv run --extra solver python -m benchmarks.wavelet.datum
uv run --extra solver python -m benchmarks.wavelet.outward
uv run --extra solver python -m benchmarks.wavelet.verification
uv run --extra solver python -m benchmarks.wavelet.gap
uv run --extra solver python -m benchmarks.wavelet.groups sweep
uv run --extra solver python -m benchmarks.wavelet.symmetry wide
uv run --extra solver python -m benchmarks.wavelet.condition
uv run --extra solver python -m benchmarks.wavelet.exchange
uv run --extra solver python -m benchmarks.wavelet.mark
uv run --extra solver python -m benchmarks.wavelet.cylinder
uv run --extra solver python -m benchmarks.wavelet.selection
uv run --extra solver python -m benchmarks.wavelet.bond
uv run --extra solver python -m benchmarks.wavelet.rechecks circle
uv run --extra solver python -m benchmarks.wavelet.figure
uv run --extra solver pytest tests/test_wavelet_lands.py
```

`matrix` covers both gauge curves and the first sweep. `push` varies order,
integration, rounding, number of modes, search depth and meridian mesh.
`audit` retries the high orders and the difficult shapes. `choices` and
`reuse` compare harmonic growth with frozen choices. `holdout` preserves
the new cases. `wide` and `axial` follow the concentrated buckle.
`speed` and `repeat` contain the timed comparisons. The table uses
`repeat` where both are available. Other elapsed times are diagnostics,
since some of the studies ran alongside tests.

`step` starts at zero. A `next` triple identifies the support, level
and position. Support −1 adds six harmonics, 0 bisects the land, 1
bisects a panel interval and 2 centers the correction on the edge.
`drive` is −1 for the preload or the winning phase index. `project`
means the Fourier projection was removed before scaling the remaining
columns. It defaults to false in the early runs. `phase` identifies the
lowest family, `families` stores all four loads in kip and `radial_mac`
is the shape comparison. The one-sided midspan jumps use land minus
panel at the positive edge of the centered land.
