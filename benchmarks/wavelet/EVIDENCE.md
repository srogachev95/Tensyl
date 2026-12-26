# Fourier plus local polynomials

## Can the common solver choose the gauge?

On the inward Design 1 drawing, **0.300 in falls below 2,680 kip and
0.325 in clears it**. The distinction survives two angular changes and
two meridian doublings. On the wide strip the first load and two axial
force probes pass after four doublings. Leave the existing solver defaults in place.

This is the first linear comparison in the [work plan](PLAN.md).
The [handbook](../../docs/validation/wavelet-lands.md#check-the-common-solver)
gives the drawing, support work, local polynomials and acceptance
tests. The [NASA source and earlier comparisons](../../docs/validation/orthogrid-cylinders.md)
explain the datum and equivalent sections. The capacities here refer
to the fixed-reference elastic pencil. Neither rib failure nor a
nonlinear collapse load follows from these calculations.

## Starting point

Commit `f0a3677` joins the compiled solver and current walls at
`8e77179` to the sector study at `020f07f`. The working branch started
from the published `main` at `e073c05`. The solver changes already on
`dev` are required for this comparison. The fixtures now use layered
walls and the current land constructor.

Before adding the new angular field I repeated the 70-drawing sector
sweep, the dense taper check and the compiled order-48 comparison.
The latter gave 2,693.0506 kip inward and 3,907.1822 kip outward.
The [original archive](results/peer/) remains separate from the
[new rows](results/common/). The cache tests compare both derivatives,
motion, virtual work, reactions and random tangent products on a taper,
a rotated and a refined barrel, one narrow strip and one altered strip
among six.

On the first attempt at the taper with a detail the sector balanced
but the reconstructed equilibrium residual reached 0.00184. Keeping
the edge columns ahead of the compact QR and transferring the smooth
curvature after the harmonics restored the wider check. The sharp
cylinder has separate admissible slope jumps. Its transfer projects the
displacement and preserves the normal constraints.

| Four-element dense taper | Free coordinates | Relative reciprocal error | Reconstructed mode residual |
| --- | ---: | ---: | ---: |
| Existing edge columns | 2,663 | 1.73 × 10⁻¹³ | 2.40 × 10⁻¹⁰ |
| Cubic detail included | 2,927 | 2.63 × 10⁻¹⁴ | 2.43 × 10⁻¹⁰ |

Both limits remain 10⁻⁷. The order-96, 144 and 192 tests with extra
quadrature first checked the projection matrix in the periodic sector.

The [first full phase check](results/reflection/original_condition.jsonl)
then lost phase 1 at 144 and 192 and phase 3 at 192, with both rules.
I changed the sharp high-order evaluation to the
[Fourier remainder](../../docs/validation/wavelet-lands.md#when-harmonics-already-represent-almost-all-of-an-edge-function).
The [second check](results/reflection/condition.jsonl) kept the
original projection tolerance. I scaled the constrained elastic bands
to unit diagonal, estimated the inverse one-norm with band solves and
recovered a prescribed random displacement. Each row takes the worst
across four phases and two rules on the four-element inward cylinder.

| Order | Largest estimated one-norm condition number | Largest relative recovery error |
| ---: | ---: | ---: |
| 36 | 60,876 | 1.21 × 10⁻¹³ |
| 96 | 10,254 | 3.09 × 10⁻¹⁴ |
| 144 | 9,475 | 2.57 × 10⁻¹⁴ |
| 192 | 3,798 | 1.42 × 10⁻¹⁴ |

These estimates depend on the scaling. They give no convergence rate.

## Can the taper comparison follow a curved generator?

The circular arc initially failed the angular projection test at
3.1 × 10⁻⁵. A local cubic representation with one common quartic
term recovered that span. The original stiffness coordinates still
failed to certify first loss after five shifts. Scaling by the
unloaded diagonal recovered the bracket. On the ellipsoid a strip
crossed zero and exposed a separate error in the dense reference
rule. Wrapping the integration cuts kept its weights at unit sum.
The [handbook](../../docs/validation/wavelet-lands.md#when-several-edge-angles-almost-coincide)
gives the resulting errors. The test of width and rotation derivatives
holds the field fixed and moves the material boundary. It compares
the two endpoint products with centered differences at every
meridian station of both frusta.

## Can one edge carry the section actions?

I clamped the start of the inward Design 1 cylinder, left the other
cut free and kept one 4 in strip. The tension case puts 10,000 lbf
per radian on the free end. The other two cases apply a torque or a
bending moment of 10⁶ lbf in. The support moment includes the work
of the normal slope. Both section readings use the same skin datum.

At eight meridian elements I repeated the calculation after rotating
the load and strip by 0.217 rad. Both limits at both edges agreed
within 6 × 10⁻⁹ in the reported force and moment units. This covers
orders 12, 24, 36 and 48, degree growth and one level of details on
all three intervals. Across all 78 rows in `bond.jsonl`, the largest
relative reaction error was 1.26 × 10⁻¹².

Rotation alone misses an important error. At midspan on the positive
edge, the parent field at order 48 gave the following differences,
land minus panel. Forces are lbf/in and moments are lbf in/in.

| Loading | Elements | ΔN22 | ΔN12 | ΔM22 |
| --- | ---: | ---: | ---: | ---: |
| Tension | 8 | +0.07525 | −0.00289 | −0.00205 |
| Tension | 32 | −0.000022 | +0.000016 | +0.0000063 |
| Torsion | 8 | −0.01596 | −0.02084 | +0.00200 |
| Torsion | 32 | +0.00000046 | +0.0000019 | −0.00000010 |
| Bending | 8 | +0.02226 | −0.00081 | −0.00062 |
| Bending | 32 | −0.0000067 | +0.0000047 | +0.0000019 |

Under tension, raising degree or adding all three detail groups on
eight elements left the hoop force difference above 0.079 lbf/in.
Refining the length cut it to 0.00010 at 16 elements. This tests the
one-sided bulk resultants. It leaves the weld toe stress open.

### Exchange the prestress before changing the modes

In the [exchange test](results/reflection/exchange.jsonl) I solved
split 10/28 and fitted order 36 on one rule with breaks at both edges
and both ends of the panel supports. For each first mode of unit elastic
work I replaced the prestress, read the new Rayleigh quotient, then
repeated the search. The rows include both exchanges and all phases.
After shuffling the columns together with their constraints and the end
force, the largest relative change in the two actions or preload vector
was 3.72 × 10⁻⁸.

| Drawing | Fitted minus split at 1/16 panel (kip) | At 1/8 (kip) | At 1/4 (kip) | Change to fitted quotient with split prestress at 1/8 (kip) |
| --- | ---: | ---: | ---: | ---: |
| Inward 1 | +0.01138 | +0.00572 | +0.00568 | +0.000008 |
| Outward 1 | +0.02000 | +0.01718 | +0.01865 | +0.000047 |
| Outward 2, 8 in reversed | +4.65078 | +0.24883 | +0.91230 | +0.001138 |
| Inward 3, 6 × 0.325 in | +0.06336 | +0.01068 | +0.00032 | −0.000017 |
| Inward 3, 0.75 × 0.36 in | +0.01082 | +0.00225 | +0.00016 | +0.000008 |

The wide strip rules out the shortest support at the 0.1% target.
At one eighth, exchanging prestress leaves almost all the discrepancy
with the modal approximation. Both methods find phase 3 on the 6 in
strip. I kept the provisional eighth-panel choice for repeated lands.

### What if two strips share an edge?

In `test_touching_strips_own_one_relative_slope` the 0.325 and 0.275 in
strips meet at zero, then at 0.217 radians. Each sector has four named
edge records and three distinct knots. The three independent in-plane
slope differences survive replay and refinement of the second strip.
The two limiting axial forces agree with the readings just inside their
own sections. Asking for acreage at the shared edge fails. These tests
cover a straight bond on a cylinder.

## Seventy development drawings

Each row in `common.jsonl` starts from the prepared drawing. The fixed
choice has Fourier orders 0, 6, …, 36 for preload, 0 through 36 for the
modes, degree 6 in the stock and 7 over the first eighth of each clear
panel. A provisional cap of π/24 rad limits reach on a single strip.
There are 30 preload columns and **no active child details**. Independent
in-plane angular slopes apply only to continuous strips on a cylinder
in linear geometry. The trial rejects overlapping supports. The treatment
of coincident owners, moving edges and nonlinear bonds remains open.

| Comparison with split 10/28 at 24 elements | Within 0.1% | Squared radial overlap ≥ 0.99 | Worst absolute load difference among completed rows |
| --- | ---: | ---: | ---: |
| Common order 36 | 70/70 | 68/70 | 0.00654% |
| Sector order 48, extra quadrature | 70/70 | 70/70 | 0.00560% |
| Split 12/36, extra quadrature | 69/70 | 69/70 | 0.00171% |

The common solver reproduced the sector calculation with the same
columns within 0.00000030 kip. The largest relative pickup difference
from split 10/28 was 4.12 × 10⁻⁸. All start forces matched +1,000 kip
within 0.001 kip. For the independent midspan integral, 63 of 70
passed at 24 elements and the remaining seven passed at 48. The same
check on uniform controls passed four of six at 24 and six of six at
48. All six used only the 13 harmonic columns.

Inward Design 3, width 0.75 in, thickness 0.36 in and offset fraction
0.2, lost the positive factor at split 12/36 with eight extra points.
Using sixteen extra points gave 686.14515 kip against 686.14518 kip
for split 10/28. The split 14/40 search also failed to bracket the
load. Both failures remain in `narrow.jsonl`.

I rebuilt that cylinder in SI on the full Cartesian circle and checked
both 6 × 6 section matrices about the same datum before comparing
loads. The drawing uses the same 24 meridian elements and a single
free axial translation at the loaded end. The [full-circle adapter](local.py)
retains the initial-stress term in the linear pencil. The extra cells
halve the spacing beside each edge on both sides.

| Angular cells | Edge levels | Load (kip) | Difference from split 10/28 |
| ---: | ---: | ---: | ---: |
| 60 | 0 | 712.426 | 3.83024% |
| 84 | 1 | 696.979 | 1.57898% |
| 132 | 1 | 687.071 | 0.13492% |
| 204 | 2 | 686.331 | 0.02703% |
| 252 | 2 | 686.243 | 0.01424% |

The last change and the final difference from split each fall below
0.02%. This supports the load. The Cartesian interpolation shares
slopes at the edge. It has yet to establish the same admissible trace
and complete mode group as the sharp trial. Keep the failed split
reference in the count. The individual rows are in `circle.jsonl`.

#### Repeat the failed factorizations in the same polynomial space

For the narrow strip I changed the scalar product used by QR. Stack the
sampled value, first derivative and second derivative with respect to
angle. Multiply all three by the same square root quadrature weights.
This gives a large norm to a column with a large curvature on a short
interval. The triangular change of basis keeps the constant first and
the two independent in-plane slopes last. The end translation, loads,
constrained span and physical energy are unchanged. The regression
test evaluates all three fields on points outside the fitting rule.

The [repeat runs](results/assembly/conditioned.jsonl) retain the failed
degrees and quadrature settings. At split 12/36 with eight extra points
the first load is 686.145074 kip. Sixteen extra points give the same
six decimals. Split 14/40 with twelve extra points gives 686.145000 kip.
The largest difference from the original split 10/28 is 0.000026%.
At 689.784884 kip all four runs give counts 1, 1, 2 and 2. With conjugate
phases these give nine real directions. The least squared radial cosine
exceeds 0.99999999999 and each phase has a witness above the gap.
The maximum relative eigenpair residual is below 3.3 × 10⁻⁹.

This resolves the high-degree angular comparison on the last drawing.
The original batch still has 69 passes in 70 attempts. With the separate
repeat all 70 have a high-degree load comparison. An independent physical
check of the shell assumptions remains a separate question.

### Two changes of governing family

The first two rows below are the individual shape misses. For each
phase I counted negative directions of the constrained pencil at the
stated load by block elimination. I checked the count against three
modes per phase, including one above the gap. Conjugate phases count
twice on the real shell. The last column compares the radial spans
on a common quadrature by the smallest squared principal cosine.

| 8 in strip, opposite offset | Elements | Gap (kip) | Counts in phases 0, 1, 2, 3 in both trials | Real modes | Least agreement |
| --- | ---: | ---: | --- | ---: | ---: |
| Outward 1 | 24 | 2,338 | 2, 2, 2, 2 | 12 | 0.99999826 |
| Inward 2 | 24 | 4,260 | 1, 1, 1, 2 | 7 | 0.99999959 |
| Outward 2 | 24 | 3,870 | 2, 2, 2, 2 | 12 | 0.99999963 |
| Outward 2 | 192 | 3,800 | 2, 2, 2, 2 | 12 | 0.99999633 |
| Outward 2 | 256 | 3,800 | 2, 2, 2, 2 | 12 | 0.99999630 |

These are **sector** comparisons with fitted order 36 and split 10/28
through 192 elements, then split 12/36 at 256. The gaps are study
choices. A near-singular intermediate pivot invalidates the count.

### Does the same group appear in the common solve?

The [common calculation](groups.py) now extracts every real direction
below the same gap and checks a witness above it in each phase. For
the other development drawings I grouped adjacent split loads while
their ±0.1% windows overlapped and used the midpoint of the first
clear gap. Inertia counts the dimension independently. I normalized
each shape to unit elastic work and checked mutual orthogonality.
With residual `r = Gv − θKv`, the norm `sqrt(rᵀ K⁻¹ r)` bounds the
distance to the nearest eigenvalue by the symmetric reduction in
[step 3](PLAN.md#3-find-the-first-buckle-including-modes-we-did-not-predict).
An interval touching the shift leaves the comparison open.

Two [initial split counts](results/reflection/groups.jsonl) had
ambiguous pivots on inward Design 3, at widths 0.75 and 1 in. I repeated
each at the **same load** with the local elastic block as metric.
If the Schur block is S and the elastic block is H, choose V with
VᵀHV = I and VᵀSV = D. Then S⁻¹ = VD⁻¹Vᵀ, so the next elimination
uses the same update. The relative pivot threshold stays at 10⁻¹⁰.
The [repeated counts](results/reflection/blocks.jsonl) were nine and
one. All 70 real multiplicities match. The least squared radial
cosine was 0.99999576 and the largest residual in the inverse elastic
metric was 1.18 × 10⁻¹⁰ or less. This compares the two finite spaces.

The [wide comparisons](results/reflection/wide_groups.jsonl) recover
the counts in the sector table through 256 elements. The least squared
cosine there was 0.99999630. A separate [test at 2,680 kip](results/reflection/gauges.jsonl)
gave two negative directions in phase zero at 0.300 in and none at
0.325 in at both 24 and 96 elements.

### Does the mesh change the group?

I repeated the search without prescribing any of the gaps in the
table. The first-load windows have to overlap on the two meshes.
Every new member can extend the upper limit, even when it appears
on just one mesh. The [lengthwise comparison](meridian.py) repeats
the counts in every phase on both meshes at each new shift. The
[record](results/separated/meridian.jsonl) includes the extra witness
in each contributing phase, the bending work, the element with the
largest bending work and the RMS half-wave for each counted shape.

| Drawing | Mesh change | Real count on each mesh | Least squared radial cosine |
| --- | --- | ---: | ---: |
| Inward 1 | 24 to 48 | 2 | 0.99999921 |
| Outward 2 | 24 to 48 | 12 | 0.99955022 |
| Wide strip | 24 to 48 | First loads disagree | Open |
| Wide strip | 48 to 96 | First loads disagree | Open |
| Wide strip | 96 to 192 | 12 | 0.99998359 |
| Wide strip | 192 to 256 | 12 | 0.99999996 |
| Wide strip | 192 to 384 | 12 | 0.99999993 |

These comparisons use a common physical rule in both directions.
The 192 and 256 meshes need 768 common intervals for the uniform
rule. I integrated each mode's elastic work a second time on the
angular sample points before comparing radial subspaces. The
[handbook](../../docs/validation/wavelet-lands.md#which-buckles-travel-together-along-the-cylinder)
defines the half-wave and the bending term.

### Did the last doubling preserve the mode on all 70 drawings?

A pair of first loads can agree while two different shapes trade
places. I reran the [24-element comparison](results/mirror/sector.jsonl)
after the assembly changes. All 70 drawings matched the split counts
by phase. The least squared radial cosine was 0.99999576. The separate
[2,680 kip test](results/mirror/gauges.jsonl) found two negative
directions with the 0.300 in gauge and none with 0.325 in, both on
24 and on 96 elements.

I then took each drawing's final order and last two meridians from
the [length calculation](results/mirror/length.jsonl). The [new group
check](results/mirror/modes.jsonl) starts again from the drawing on both
meshes. It finds all neighboring loads with overlapping windows,
checks the count in each phase and retains a mode above the group.
The radial comparison uses the common integration rule described above.
None of these searches enters the 510 solves for load and section checks.

| Lengthwise change | Drawings | Real modes per group | Least squared radial cosine |
| --- | ---: | --- | ---: |
| 48 to 96 | 64 | 1, 2, 3, 4, 6, 11, 12 | 0.99999149 |
| 96 to 192 | 4 | 12 | 0.99999969 |
| 192 to 384 | 2 | 12 | 0.99999969 |

The phase counts agreed on all 70 pairs. The closest approach to the
0.99 shape threshold came on outward Design 3 with a 2.5 in strip.
The RMS half-waves on the final meshes ranged from 5.92 to 50.78 in.
The second integration recovered unit elastic work within 3.61 × 10⁻¹⁰.
These are comparisons of the final lengthwise change at the accepted
angular order. They do not test a still higher angular order on the
finest mesh or establish agreement with another shell theory.

## Which changes survived refinement?

The two gauge comparisons in `checks.jsonl` give 2,671.858 and
2,692.330 kip at 96 elements. On outward Design 2 the successive
order-36 loads are 3,860.157, 3,811.217, 3,796.359 and 3,795.299 kip.
The last matches split 10/28 at 192 elements within 0.3931 kip.
At that mesh the transmitted start force is +1,000 kip and the midspan
integral is −1,000.00000024 kip. The first 65 kip of change along
the length would be missed by checking only the circumference.

The first 192-element attempt exceeded the 1 GiB band allowance.
The iterative fallback was interrupted because it supplies no lower
bound. The original estimate is in `untrimmed.jsonl`. After omitting
fixed slots from the band height, the widest phase needs at most
340 free coordinates per node. Three double-precision bands of height
680 over 193 nodes fit in 1,070,918,400 bytes. This excludes other
workspace. The original 0.1% load tolerance passed once along the
length. Two passes are required. The next doubling exceeds the allowance
and `budget.jsonl` retains the failed request with the full pair.

### A second comparison at 384 elements

The [reflection test](../../docs/validation/wavelet-lands.md#when-a-reflection-supplies-the-other-real-mode)
reduces only the conjugate pairs. Inward Design 1 at order 36 retains
4,026 coordinates in each paired phase instead of 8,052. Dense tests
on rotated cylinders with three and six repeats compare both tangent
products and the first four pairs with the unrestricted bands.

I initially evaluated the reflected basis at new points. Four narrow
strips failed the parity test. Reversing the ordered quadrature and
fitting its reflected values by weighted least squares avoids evaluating
a narrow polynomial a few ulps away. I retained the same tolerance.
Across the [70 repeated calculations](results/reflection/sweep.jsonl)
the largest relative change in any of the 280 first phase values was
8.92 × 10⁻¹¹ or less. The largest change in first load was below
0.00000015 kip. This tests equivalence of the two representations.

For the 8 in reversed strip at 384 elements the widest phase is now
periodic. At most 176 free coordinates per node require 572,436,480
bytes for two bands and one factor. The first load is 3,795.231 kip.
The successive changes from 96 through 192 and 384 elements both pass
the 0.1% load test and the 0.5% tests on the two axial force readings.
The load differs by nearly 65 kip from the first 24-element calculation.
The [mesh history and section checks](results/reflection/wide.jsonl)
include a separate 256-element run at 3,795.250 kip. The 384-element
start force was +999.99999999 kip and the midspan integral was
−1,000.00000001 kip. The midspan jumps at the positive edge were
+0.000641 lbf/in in hoop force and +0.0000439 lbf in/in in hoop moment.

The independent cylinder derivation in `cylinder.py` uses physical
tangents and a unit normal. With axial and circumferential tangent
increments a and b, the quadratic membrane terms are a·a, b·b and
2a·b. Differentiate normal orthogonality and unit length to recover
the bending terms. See the [shell energy](../../docs/theory/shell-energy.md).
It shares ABD, boundary conditions and the sector eigensolver.
On the nominal pair and the wide strip, the largest midspan RMS
difference was 0.000358 lbf/in for a membrane component and 0.0000231
lbf in/in for a moment. The largest load difference was 0.249 kip.
The absolute outward result near 3,905 kip remains open against the
4,077 kip smeared STAGS model. Keep the 3,329 kip detailed model separate.

## When should the next solve change the order?

The [length sweep](length.py) starts on 24 elements with the degree
6/7 field at orders 24, 30 and 36. Solve the linear preload at each
order. At midspan request axial line force at the center of the land
and at 0.4 rad in the panel, plus the ratio of the two arc means.
Check the start force and section integral against the applied pair.
The test in [linear_check.py](../../src/tensyl/shells/analysis/linear_check.py)
requires two successful changes in each direction. Use 0.1% for first
load, 0.5% for the two point forces and pickup, and 0.0001% of the
applied thrust for force balance. Limit the search to 15 solves,
four meridian doublings and the existing 1 GiB band estimate.

[The first 70 histories](results/assembly/length.jsonl) retain all
four failures at the original order limit. Three exhausted the
meridian budget. On the 6 in inward strip with a 0.400 in gauge,
the order-24 search at 384 elements could no longer certify its
first load. All four failures showed the same pattern on the first
three meshes. The order-36 load and readings settled along the length,
but one of the two angular changes was too large.

The [four fresh retries](results/assembly/retry.jsonl) start at the
same three orders. When only the angular comparison fails, take the next
six harmonics on all three meshes before doubling again. Keep the
original budget and permit orders through 48. All four stopped after
12 solves, each with two successful angular changes through order 42
and two successful meridian changes through 96 elements.

| Design 3 | Width, in | Gauge, in | First load, kip |
| --- | ---: | ---: | ---: |
| Outward | 4 | 0.325 | 860.372 |
| Inward | 6 | 0.200 | 526.162 |
| Inward | 6 | 0.325 | 573.213 |
| Inward | 6 | 0.400 | 590.408 |

Counting a drawing once after the retry gives 64 on 96 elements, four
on 192 and two on 384. The largest final force discrepancy was below
5.21 × 10⁻⁹ of applied thrust. Both 384-element drawings are the wide
reversed Design 2 strip. First loads fell from 4,242.37 to 4,159.21 kip
inward and from 3,860.16 to 3,795.23 kip outward. Six of the 70 final
loads differed from order 36 on 24 elements by more than 0.1%.
These comparisons cover the requested readings and first load. The
full group was checked separately on the wide outward strip. The
length sweep used concurrent jobs for the last 61 drawings. Use the
separate pinned timing trials for performance.

### Which angular trials can wait?

A mesh that fails the length check at order 36 cannot supply the final
answer. Start there. Keep the two lower orders for the last two meshes
after both lengthwise changes pass. Compute each larger interval
against the smaller candidate even if the larger calculation ran
first. When the angular test fails, keep the three meshes and raise the
order. The two new meridian changes and four angular comparisons all
have to pass. A budget stop before the last comparison leaves the
multiplier open. The accepted row can precede the last solve in time.

The [repeat on all 70 drawings](results/mirror/length.jsonl) starts
from scratch with the same force, pickup and first-load tolerances.
The [audit](length.py) compares one successful history per drawing,
using the four earlier retries where needed. This excludes the four
failed attempts from the earlier work count. Three processes shared
the machine, so compare the number of solves here.

| Final elements | Order | Drawings | Earlier solves each | Length first |
| ---: | ---: | ---: | ---: | ---: |
| 96 | 36 | 60 | 9 | 7 |
| 96 | 42 | 4 | 12 | 10 |
| 192 | 36 | 4 | 12 | 8 |
| 384 | 36 | 2 | 15 | 9 |

The total fell from **666 to 510 solves**. All 70 final meshes and
orders agreed. The largest load change was under 8 × 10⁻⁹ kip.
Both axial readings and pickup matched at the recorded precision.
The largest final force error was 5.21 × 10⁻⁹ of applied thrust.
These checks still use full meridian doublings. They do not select
individual elements or polynomial reach.

### Where is the largest compression?

The two midspan readings miss the largest axial force. I added
the minimum signed N11 on the land and on the adjacent panel to
[three searches](results/fold/peaks.jsonl). Each comparison checks
both fields at the stations selected by either mesh. I halved the
reporting intervals within each region and along each element and
included those stations too. A change of controlling member or
fiber leaves the peak unresolved.

On inward Design 1 the panel minima at 24 and 48 elements were
−1,434.87 and −1,431.88 lbf/in. Their difference was only 0.21%.
The first was one element from a cut. The second was at the cut
beside the strip. At the latter station the coarse mesh gave
−1,372.63 lbf/in. The **4.13%** difference at the same station
fails the 0.5% comparison. The first search stopped at 384 elements
when the solver could not certify the lowest mode.

All five searches on the first block gave a residual above
10⁻⁹. Scaling by the elastic diagonal alone also failed. I
[repeated the three searches](results/fold/corrected.jsonl)
after adding [one correction](../../docs/validation/wavelet-lands.md#what-if-the-residual-stops-falling)
with the existing shifted factor and summing the band rows with
compensation. On the 384-element inward mesh the largest family
residual was 4.35 × 10⁻¹⁰ or less. The bracket was 2,692.32917 to
2,692.32945 kip. The land and panel peaks still changed by 1.21%
and 1.47%. The combined request stopped at the mesh limit.

On outward Design 1 the last doubling to 384 elements changed the
land and panel peaks by 1.34% and 1.49%. Keep those readings open.
On outward Design 2 with the reversed 8 × 0.180 in strip, the
same checks passed at 384 elements and order 36. The last changes
at competing sites were 0.0084% and 0.0863%. The sampled minima
were −1,476.99 and −1,810.85 lbf/in. A converged finite grid cannot
settle whether the continuum has a singularity at the end of a seam.

### What can we report at the cut?

I [checked the two cuts separately](results/fold/ends.jsonl) under
the same −1,000 kip axial pair. The start cut carries +1,000 kip.
The [static calculation](end_force.py) records the signed integral,
the mean force per unit width on the land and the panel, their ratio
and both edge limits. No eigenvalue enters this comparison.

With uniform spacing, the largest cut imbalance at 384 elements
was 29.2 lbf inward and 30.0 lbf outward, rounded up. The target
is 1 lbf. I repeated the doublings with shorter elements at both
ends. Require two successive changes within 0.5%, with the two
latest meshes in balance. Repeat orders 42 and 48 on those meshes
and all seven local checks on the last one. For the section
integral I compared quadrature orders of at least 36 and 72.

| Design 1 | Elements | Mean land N11 (lbf/in) | Mean panel N11 (lbf/in) | Largest change in means or pickup | Largest corner change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Inward | 192 | −3,138.82 | −1,413.28 | 0.143% | 4.15% |
| Outward | 384 | −3,122.21 | −1,413.89 | 0.158% | 4.33% |

The means shown are at the start. The changes include both ends.
Raising the two degrees together from 6/7 to 8/9 exposed both
corner discrepancies. Use the averages for this comparison. The
force per inch where the weld reaches the cut remains unresolved.

### Do the local degree and reach change the answer?

On each selected meridian and Fourier order I [repeated the
solve](results/fold/polynomials.jsonl) at seven other settings.
I raised the stock from 6 to 7 to 8 with the panel held at 7,
then the panel from 7 to 8 to 9 with the stock held at 6. Both
changes must pass relative to the candidate and the last change
must also pass relative to the first. Then I raised both together.
For the last two trials I shortened and lengthened the panel support
by 25%, changing both the clear-length fraction and the cap.

| Change at fixed order and meridian | Largest load change | Largest change in either axial probe | Largest pickup change |
| --- | ---: | ---: | ---: |
| Stock degree | 0.00318% | 0.0000364% | 0.0000472% |
| Panel degree | 0.00835% | 0.000121% | 0.0000592% |
| Both degrees | 0.01153% | 0.000128% | 0.000108% |
| Shorter support | 0.00710% | 0.0000591% | 0.0000370% |
| Longer support | 0.03180% | 0.000111% | 0.0000570% |

Each entry rounds up. The inward Design 2 strip at 8 × 0.180 in
and reversed offset gave the largest change in load. Changing both
degrees together had a larger effect than raising the stock alone.
The largest effect came from the longer support. All 70 retained
6/7 with a reach of one eighth
of the clear panel capped at π/24 rad. Each solve rebalanced the
load and searched all four phases. The seven checks added 490
solves to the earlier 510. I ran the drawings in three concurrent
processes, so use the separate timing runs for speed comparisons.
The last two meridians and their mode groups remain the ones checked
above. The extra seven trials check load and readings only.

The [selector](../../src/tensyl/shells/analysis/linear_selection.py)
raises the failing degree by two, or both after a joint failure. A
reach failure raises the panel degree. Each new candidate has to pass
both angular and lengthwise checks again. A stop at the degree,
solve or memory limit gives the next trial and withholds the factor.
The tests cover tighter restarts and forced failures on each support.
The drawings above tested the stopping rule at 6/7.

#### What if both degrees start at three?

The [first attempt](results/fold/cubic.jsonl) passed both nominal
drawings in 14 trials each. On the wide reversed Design 2 strip,
the inward trial needed 46 attempts. It advanced through 5/5 and
7/7 before accepting 4,159.203 kip at 384 elements. On the outward
drawing the cubic calculation reached order 48 on 192 elements
and stopped without a load.

The [retry](results/fold/retry.jsonl) keeps those 16 failed trials.
At the harmonic limit a cheaper start can retry at the tested 6/7
degrees if two higher degrees fit the budget. The new attempt begins
on the original mesh. This gave 3,795.231 kip at 384 elements after
32 total trials. A restart with a smaller budget keeps the stop.
On these two wide strips the 6/7 start took 16 trials each. Keep it
for the development sweep.

## How much of the outward shortfall comes from the mesh?

The [Design 1 calculation](outward.py) follows
[Thornburgh and Hilburger, sections 2 and 6, Table 6.2](https://ntrs.nasa.gov/api/citations/20110004012/downloads/20110004012.pdf).
Keep the outer skin at 108 in and the midsurface at 107.95 in. The
0.325 in land center moves from −0.1125 to +0.1125 in relative to the
skin middle. Independent integration of the two ABDs uses the
[wall assumptions](../../docs/validation/orthogrid-cylinders.md#hold-the-skin-outer-radius-fixed).
The order-36 load moved from 3,905.268 to 3,903.570 kip under meridian
refinement. The 173.43 kip shortfall remains. Inward gave 2,692.330
against 2,693 kip.

I used the [separate cylinder derivation](cylinder.py) with split
10/28 at 24 and 48 elements to measure the geometric work of each
resultant. Keep the eigenvector fixed for the first quotient, then
search all four families again. The [results](results/assembly/outward.jsonl)
include the inward control, both meshes and two changes to the land
offset with a fresh equilibrium. The following outward values use
48 elements. Only the first row uses the complete equilibrated stress.

| Geometric work | Same shape, kip | First load, kip | Phase |
| --- | ---: | ---: | ---: |
| Full | 3,903.65 | 3,903.65 | 0 |
| Omit moment work | 3,894.40 | 3,894.36 | 0 |
| Omit hoop membrane work | 3,901.83 | 3,901.64 | 0 |
| Omit membrane shear work | 3,903.49 | 3,903.49 | 0 |
| Average axial force within each material | 3,896.58 | 3,896.56 | 0 |
| Average axial force around the whole cut | 5,113.69 | 4,404.85 | 2 |

The land's axial contribution is 48.28% of the total geometric work
in the outward mode, against 30.84% inward. This is a work fraction,
not the fraction of applied force. Changing the load split can move the
first load and the phase substantially. These sensitivity cases cannot
identify what STAGS did. A comparison needs the axial field, the
effective section matrices and a common displacement from that model.
Keep the 3,329 kip detailed model separate.

### Could a common in-plane slope account for the gap?

The [bond comparison](continuity.py) uses the independent cylinder
variations and 48 elements along the length. Keep two polynomial
intervals per sector and integrate each at the same points in both
calculations. In one calculation remove the land-only slope columns.
This imposes the same in-plane derivatives on either side of the
edge. Displacement and normal rotation remain continuous in both.
Repeat the preload, swap the two stress fields and search all four
phases with each field. With a given prestress, the shared-slope
space is contained in the other. Its first load in each phase must
be at least as high.

| Outward degrees | Independent slopes, kip | Shared slopes, kip | Shared slopes with original prestress, kip | Independent slopes with shared-slope prestress, kip |
| --- | ---: | ---: | ---: | ---: |
| 4/10 | 3,903.77 | 3,939.83 | 3,939.96 | 3,903.54 |
| 6/14 | 3,903.67 | 3,919.07 | 3,919.17 | 3,903.55 |
| 8/20 | 3,903.66 | 3,911.65 | 3,911.71 | 3,903.59 |
| 10/28 | 3,903.65 | 3,908.30 | 3,908.34 | 3,903.61 |
| 12/36 | 3,903.63 | 3,906.65 | 3,906.68 | 3,903.61 |

On the [ten comparisons](results/mirror/continuity.jsonl)
the added constraint raised the inward load by 9.52 to 0.88 kip as
degree rose. Outward, the largest increase was 36.06 kip against a
shortfall of about 173 kip. At 12/36 the increase was 3.02 kip.
Exchanging the outward prestresses moved either result by less than
0.24 kip. Most of this sensitivity comes from the allowed motion
during buckling. These tests neither establish the STAGS interpolation
nor close the difference.

### Does one offset explain the three exterior differences?

The [three positions](datum.py) start with the physical strip flush
with the smooth skin face. Move it toward the ribs by half a skin
thickness, then by a whole skin thickness, leaving the entire acreage
unchanged. This makes the middle trial's land offset independent of
the skin gauge. It is 0.1625 in outward on all three exterior drawings.
The choice was explored after seeing Table 6.2. It supplies a hypothesis
for checking the original input. The published table gives no local
field or land offset card that could confirm it.

The [18 rows](results/datum/position.jsonl) include all inward controls
and [loads in kip](../../docs/validation/wavelet-lands.md#where-does-the-land-start).
For Designs 1, 2 and 3 the exterior differences changed from −4.254%,
−4.592% and −3.111% to −0.076%, −0.004% and −0.108% with the half-skin
change. Moving the full thickness overshot all three. The original
inward drawings agreed within 0.18%. All three moved further away
when the strip started at the middle.

What changed in the work? On outward Design 1 at 48 elements I used
split 10/28 to hold the original displacement fixed. Moving only the
land center from +0.1125 to +0.1625 in raised the elastic work by
7.583%. With the old stress, the quotient increased from 3,903.65
to 4,199.66 kip. Rebalancing the new stock changed compressive work
by −0.0294%, moving the quotient to 4,200.89 kip. Allowing the shape
to change and searching all four phases brought the load down to
4,073.94 kip. The force redistribution alone cannot explain that rise.
Use the original 4.25% shortfall for the unchanged flush geometry.

### Independent spatial shell

The [spline shell](spatial.py) has no Tensyl imports. The
[comparison](spatial_check.py) passes the dimensions and the two
section locations. It checks the ABD matrices at the same datum and
compares six midspan resultants before computing the modes. The
[16 rows](results/datum/spatial.jsonl) and [handbook table](../../docs/validation/wavelet-lands.md#does-a-separate-spatial-shell-agree)
use the drawing and signed end forces of the preceding test.

Use axial position and clockwise arc length on the exact cylinder.
For tangent increments \(a,b\) and original tangents \(x,y\), expand
the area vector as
\(x\times y+h(a\times y+x\times b)+h^2 a\times b\).
Normalize through second order, contract with the second derivatives
of the deformed position and polarize the resulting quadratic forms.
This gives the geometric work for each of the six resultants in the
[reference metric](../../docs/theory/shell-energy.md). Four axial end
conditions hold both the radial motion and its slope at zero. The
loaded axial coordinates share one displacement under the sector
force of −1,000/6 kip. The other phases have zero axial end motion.

The axial splines have degree four. The clockwise splines have degree
five and a repeated knot at the strip edge. Tie the radial derivatives
there and at the sector boundary. The two in-plane derivatives can
differ. The end rotation between adjacent sectors multiplies the whole
field by the appropriate complex phase. Compare the clockwise field
to the conjugate of the increasing-azimuth Fourier field.

Increase the axial spans from 36 to 48, then the panel and strip spans
from 28/4 to 36/6. The wide strip uses 72 to 96 and 22/5 to 30/7.
Finally add two Gauss points along each axis in every span. The last
change moved every load by less than a millionth of a kip.
The sparse search checks positive pivots immediately below the lowest
Rayleigh quotient and counts negative pivots in a common gap.
A row interchange or ambiguous pivot supplies no count.
The [initial run](results/datum/ambiguous.jsonl) lost phase 2 on the
coarsest shifted drawing. The largest imaginary pivot was 4.71 × 10⁻⁷,
above 10⁻⁷. I repeated the same shift on the equivalent real system.
Each complex eigenvector gives two real vectors so an odd count fails.
The repeated calculation recovered the two complex directions in phase 2.
Every row now reports retries. This is a working-precision check.

## What changes without a repeated sector?

The [full-circle benchmark](circle.py) uses a 0.75 in strip on inward
Design 1. On a second drawing it repeats that strip six times, widening
the third to 1.25 in. Every strip has a separate name. Neither solve
assumes a repeated sector or a mirror plane. The split reference uses
one polynomial interval on each strip and six on the clear panel of
the single-strip drawing. On the six-strip drawing there is one
interval on each panel. Both ends of each strip have independent
in-plane slopes. At the loaded cut all axial values share one
translation. The work of the total load enters just once.

The [first numbering](results/circle/initial.jsonl) exceeded the band
limit for split 8/20 on six strips. Numbering adjacent angular supports
together and folding the circle at the opposite generator reduced the
actual band height. The [second run](results/circle/sweep.jsonl) retains
the same limit. Both methods passed the 0.001 kip section balance
check at 24 elements. Order 36 and split 10/28 still exceeded the
limit on six separately named strips.

| Pattern | Gap, kip | Real count | Split 8/20, kip | Common order 24, kip |
| --- | ---: | ---: | ---: | ---: |
| Single | 3,004 | 1 | 2,997.435 | 2,997.443 |
| One altered | 2,992 | 1 | 2,985.871 | 2,985.888 |
| Six equal 4 in strips | 2,698 | 2 | 2,692.685 | 2,692.740 |

I counted real modes by inertia and extracted a witness above each
gap. On a common rule split at both sets of breaks I compared the
radial subspaces and integrated squared displacement on each strip.
Summing the latter over an elastically orthonormal group makes it
independent of rotations within that group. The [six comparisons](results/circle/groups.jsonl)
with split 6/14 and 8/20 had least squared cosine above 0.99999996
and worst strip motion difference below 0.023%.

For a speed comparison I require 0.1% on load, squared cosine at
least 0.99, the same real count and 0.5% on the integrated motion of
every strip. [Order 12](results/circle/cheaper.jsonl) missed the last
test by a wide margin on both drawings. The single strip missed by
5.55% even though its first load passed. Order 18 gave 0.159% on
the single strip and 0.213% on the altered drawing. Time order 18
and split 4/10, 5/12, 6/14 and 8/20 with the same end shortening,
midspan resultant, individual strip forces and first-load bracket.
This is a fixed-space timing. The separate mode comparisons and the
time to choose the space stay outside the clock.

## Time and memory on the nominal pair

The common order-36 calculation missed the 200 ms target on both
drawings. The search alone cost a median 711 ms inward and 705 ms
outward. Preload took about 128 ms and preparation and recovery about
2 ms each. I would investigate the cost of the paired real phases
before spending time on the detail selector.

| Trial | Ribs | Fresh process (ms) | Warm median (ms) | Warm 95th percentile (ms) | Fresh peak (MiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| Common 36 | Inward | 1,209 | 842 | 930 | 580 |
| Split 6/14 | Inward | 279 | 133 | 157 | 249 |
| Split 8/20 | Inward | 413 | 270 | 290 | 325 |
| Common 36 | Outward | 1,055 | 838 | 938 | 581 |
| Split 6/14 | Outward | 280 | 138 | 159 | 249 |
| Split 8/20 | Outward | 426 | 279 | 298 | 325 |

![On both nominal drawings the common solver used the most time and memory. The load differences were all below six parts per million.](nominal.svg)

Revision `13f7dd1` ran one thread with the Numba disk cache retained.
Each fresh process started its timer after imports. In one shared
process I discarded one warmup per trial and rotated all six trials
through 20 passes. Each run includes preparation, linear equilibrium,
section readings and all phases at 24 elements. All completed. The
warm memory record is the high-water mark of the shared process, so
the table uses fresh processes for memory.

The common-to-split 6/14 median time ratios were 6.31 inward and
6.09 outward. Resampling the 20 paired passes together 10,000 times
gave 95% percentile intervals of 6.19–6.36 and 6.03–6.16. These
timings compare fixed calculations. The split benchmark uses mirror
symmetry and its own section recovery. The common solver also checks
the full-circle residual. Neither timing includes adaptive selection,
the independent mesh checks or export. The 6/14 split loses accuracy
on other drawings. No timing here qualifies a default.

### Repeat with reflection

The [second timing run](results/reflection/timing.jsonl) on `b65a16a`
used the same protocol with all eight trials in every pass. I measured
the first load and section results. Extracting the whole mode group
and checking other meshes cost additional time.

| Inward / outward | Warm median (ms) | Warm 95th percentile (ms) | Cold (ms) | Fresh peak (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Full pair | 819 / 816 | 836 / 826 | 1,148 / 991 | 581 / 581 |
| Reflection | 493 / 504 | 505 / 510 | 652 / 660 | 388 / 388 |
| Split 6/14 | 126 / 130 | 134 / 136 | 253 / 253 | 249 / 249 |
| Split 8/20 | 257 / 269 | 263 / 271 | 384 / 404 | 325 / 325 |

The 95% paired intervals for the ratio to full pairs were 0.600–0.604
inward and 0.615–0.618 outward. Relative to split 6/14 they were
3.87–3.94 and 3.83–3.89. Both nominal trials still miss 200 ms.

### Which work can the preload share with the modes?

The next implementation projects one elastic meridian integral per
fixed strip. For the initial stress it pulls back the Hessian of each
unit section action and combines those contributions with the stresses
at each angle. Tests on rotated cylinders with 1, 2, 3 and 6 strips
compare the elastic matrix, geometric blocks and random products with
point integration. The relative limits are 10⁻¹² on the matrices and
10⁻¹¹ on the products. The comparison includes the panel and the
change of stiffness on the stock separately.

The restart test interrupts a comparison after four trials. It changes
the reported first load, tightens the tolerance and continues with a
fifth trial. All five values and the individual comparison decisions
match a new solve. I also saved a trial with stock details to JSON
and replayed it on the refined meridian without repeating selection.

On `009d447` the [third timing run](results/separated/timing.jsonl)
gave the following times. The median preload fell to 24 ms on both
nominal cases. The searches still cost 345 and 358 ms. Split 6/14
was three times as fast on these two fixed problems.

| Inward / outward | Warm median (ms) | Warm 95th percentile (ms) | Cold (ms) | Fresh peak (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Full pair | 701 / 698 | 705 / 703 | 1,008 / 860 | 567 / 567 |
| Reflection | 373 / 385 | 375 / 387 | 523 / 536 | 375 / 374 |
| Split 6/14 | 124 / 129 | 125 / 130 | 271 / 247 | 251 / 249 |
| Split 8/20 | 256 / 267 | 260 / 269 | 380 / 393 | 325 / 325 |

The paired 95% ratios to split 6/14 were 2.989–3.002 and 2.984–3.002.
The [70 group checks](results/separated/groups.jsonl) retained the
0.00654% worst load difference and the 0.99999576 least squared cosine.
The [wide strip](results/separated/wide.jsonl) again passed through
384 elements at 3,795.231 kip.

### What does the reference metric cost?

The uniform unloaded reference has the same meridian stiffness at
every angle. For the sharp cylinder I integrate it once, project the
angular products and scatter a chunk of elements directly into the
band. This avoids forming all dense reference blocks at once when six
different named strips require the full circle. The random displacement
checks in `test_unloaded_metric_matches_pointwise_elastic_work` compare
the squared scaled norm with pointwise integration for one and six
strips, including both normal restrictions and the inverse map.

### Did any fixed workload earn a change of method?

**No.** On `a90c7c9` I repeated the [nominal pair](results/circle/nominal/timing.jsonl)
and the [two full circles](results/circle/timing.jsonl) on one thread.
Each trial has a fresh interpreter, a discarded pass and 20 interleaved
warm passes. The memory column measures the fresh process. The 1 GiB
check covers only the three direct bands. It cannot bound the process
when preload assembly also needs large arrays.

| Drawing and method | Median (ms) | 95th percentile (ms) | Cold (ms) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Inward / outward, paired 36 | 337 / 349 | 340 / 373 | 500 / 530 | 368 / 370 |
| Inward / outward, split 6/14 | 132 / 134 | 135 / 138 | 258 / 277 | 249 / 250 |
| One strip, common 18 | 549 | 556 | 2,242 | 664 |
| One strip, split 4/10 | 286 | 290 | 431 | 292 |
| One strip, split 5/12 | 321 | 325 | 462 | 345 |
| One strip, split 6/14 | 610 | 617 | 777 | 403 |
| One strip, split 8/20 | 1,169 | 1,179 | 1,424 | 642 |
| One altered, common 18 | 5,853 | 6,010 | 6,330 | 2,429 |
| One altered, split 4/10 | 347 | 354 | 495 | 346 |
| One altered, split 5/12 | 718 | 739 | 871 | 431 |
| One altered, split 6/14 | 861 | 936 | 1,006 | 536 |
| One altered, split 8/20 | 1,968 | 2,058 | 2,153 | 909 |

![Warm time and first-process memory versus first-load error](circle.svg)

The [comparison](circle_score.py) requires every timed row to pass.
For split against split I bounded the largest principal angle by adding
the two angles through the common order-24 space. All four split
choices passed on these two drawings. Split 4/10 came closest to the
0.5% motion limit at 0.418% on the altered strip pattern. This says
nothing about its suitability on the other 70 drawings.

The common-to-split median ratios with 95% paired intervals were
2.56 (2.54–2.58) inward and 2.60 (2.57–2.62) outward, then 1.92
(1.91–1.93) with a single strip and 16.85 (16.71–16.96) with one
altered strip. The fixed calculations missed the proposed 10% saving
on all three workloads. Leave defaults unchanged and keep the blind
drawings closed. The first place to look for savings is the coupled
full circle. Split touches only the adjacent polynomial intervals
when assembling one patch. The current common calculation forms
products across the entire angular basis.

### Repeat the comparison after the assembly changes

The first three losses led to a second fixed trial. The [driver](assembly.py)
uses the same physical strips and two independent in-plane slopes at
each strip. Use cubic stock, zero panel reach and no child details.
The two cubic endpoint functions remain active. Use order 17 on the
single strip and 18 elsewhere. Order 16 on the single strip missed the
0.5% local motion test at 0.66%. These choices come from development
drawings. They carry no automatic accuracy guarantee.

I added split 4/9 and still lower degrees to the comparison. Each
full-circle trial uses the same shifted search, including its initial
estimate. On the repeated sector compare against split 10/28. Require
the correct real count in every phase, squared radial agreement of at
least 0.99, 0.1% on load, 0.5% on shortening and pickup, and 0.001 kip
on both the section integral and the start reaction. On the two full
circles keep the earlier checks against split 8/20. The [scoring
script](assembly_score.py) includes each failed drawing in the results.
All searches are on the same 24-element meridian. Mode comparisons
run outside the clock for both methods.

The [recorded times](results/assembly/timing.jsonl) on `bf0cdc3` cover
32 drawing and method combinations. Each has a fresh process, one
discarded pass and 20 warm passes. One thread, the existing Numba disk
cache and the same M5 Pro were used throughout. The intervals below
resample the paired passes together 10,000 times.

| Drawing | Common median / p95, ms | Fastest passing split | Split median / p95, ms | Common / split, 95% interval | First process peak, MiB, common / split |
| --- | ---: | --- | ---: | --- | ---: |
| Inward | 100 / 133 | 4/9 | 79 / 117 | 1.28 (1.11–1.57) | 229 / 206 |
| Outward | 97 / 132 | 4/9 | 93 / 116 | 1.05 (0.97–1.21) | 228 / 206 |
| Single | 160 / 211 | 4/9 | 167 / 220 | 0.96 (0.82–1.11) | 383 / 270 |
| One altered | 1,087 / 1,507 | 4/10 | 365 / 480 | 2.98 (2.74–3.32) | 815 / 346 |

![Warm time and fresh process peak versus load difference for each passing method](assembly.svg)

Both nominal medians fell below 200 ms. The 4.2% saving on a single
strip fell short of 10% and its interval includes no change. The
altered pattern still costs the most. The [group checks](results/assembly/groups.jsonl)
show why its fastest passing split uses a higher degree. Split 4/9
passed the load tolerance there but missed the local motion on a strip.
The measured changes include a smaller space, assembly changes and a new
shift estimate. They do not isolate the effect of any one change.

### How much does the mirror save?

On `7830fbf` I repeated the same ladder, acceptance tests and
interleaving. The [timing rows](results/mirror/timing.jsonl) and
[independent group comparisons](results/mirror/groups.jsonl) include
all 32 combinations. The pressure-free calculation now gets the
linear strain rows from the unit-resultant gradients. Both stiffness
bands share the fixed angular samples. In the full-circle cases, the
solver checks the mirror through the single or widened strip. Both
drawings passed a positive-definiteness test on the odd space at the
first even load. Each took five factorizations and 27 products. The
group comparison still uses the unrestricted circle.

| Drawing | Common median / p95, ms | Fastest passing split | Split median / p95, ms | Common / split, 95% interval | First process peak, MiB, common / split |
| --- | ---: | --- | ---: | --- | ---: |
| Inward | 65 / 127 | 4/9 | 56 / 76 | 1.16 (1.09–1.27) | 226 / 209 |
| Outward | 64 / 98 | 4/9 | 59 / 84 | 1.09 (1.05–1.20) | 231 / 214 |
| Single | 85 / 134 | 4/9 | 127 / 178 | **0.67 (0.66–0.75)** | 388 / 271 |
| One altered | 409 / 665 | 4/10 | 257 / 303 | 1.59 (1.45–1.68) | 699 / 349 |

![First-load error, time and peak memory for each passing calculation](mirror.svg)

The single strip cleared the proposed 10% threshold with a 32.8%
lower median. The difference in local motion was 0.417%, close to
the 0.5% limit. Split 4/9 missed that reading on the altered drawing
by 33.5% despite passing on load. Split won on both nominal drawings
and the altered strip. Its fresh process also used less memory in
each comparison. These are within-run comparisons. The different
split times across runs show why a speedup cannot be inferred from
the two common medians on different runs.

With the [two wider checks](results/mirror/windows.jsonl) included,
the nominal warm medians were 341 ms inward and 342 ms outward.
The 95th percentiles were 344 and 346 ms. All 40 warm trials passed.
These checks use 24 elements throughout. The single-strip timing
advantage applies only to the fixed calculation.

### What changes when every phase uses the mirror?

On `c47b4b2` I summed the weighted geometric work of reflected
quadrature points once. Each phase uses its own perturbation basis.
For phases 0 and 3, I checked the even and odd spaces separately.
Either can govern. Against the unrestricted real matrices the largest
relative difference over [280 phase minima](results/fold/sweep.jsonl)
was 8.90 × 10⁻¹¹. The first loads differed by at most
0.00000015 kip. The tests also include two and three repeats, rotation
through 0.217 rad and a repeat with the cache disabled.

I reran all [32 fixed calculations](results/fold/timing.jsonl) with
the same [independent group checks](results/fold/groups.jsonl) on
one thread. Each row below compares 20 interleaved warm timings on
24 elements against the fastest passing split degree. The first
process supplies the separate peak memory measurements.

| Drawing | Common median / p95, ms | Split degrees | Split median / p95, ms | Common / split, 95% interval | Peak MiB, common / split |
| --- | ---: | --- | ---: | --- | ---: |
| Inward | 52.6 / 55.6 | 4/9 | 51.6 / 53.9 | 1.020 (1.005–1.028) | 233 / 206 |
| Outward | 52.2 / 53.5 | 4/9 | 53.6 / 59.5 | 0.973 (0.959–0.980) | 233 / 206 |
| Single | 79.4 / 81.0 | 4/9 | 114.6 / 116.1 | **0.693 (0.691–0.696)** | 372 / 270 |
| One altered | 368.4 / 460.4 | 4/10 | 248.9 / 257.5 | 1.480 (1.461–1.551) | 699 / 346 |

Only the single narrow land cleared the 10% margin. The nominal
medians now agree to within 3%. Split still used less memory in
every comparison and won decisively on the altered drawing.

Including [both wider angular checks](results/fold/windows.jsonl),
all 40 warm nominal trials passed. Inward and outward medians were
273 ms each, with 95th percentiles of 284 and 285 ms and first
process peaks of 403 and 387 MiB. These measurements exclude
refinement along the length, local degree selection and a separate
mode count. Across [all 70 drawings](results/fold/guards.jsonl)
the two checks preserved each decision. Thirty-five passed, 28 needed
a wider search and seven still failed the section test.

#### Would the cheaper trial work across the sweep?

No. In the [70 development drawings](results/assembly/sweep.jsonl) the
cubic order-18 trial passed the load tolerance on 40 and the midspan
section balance on 63. Only 35 passed both. On outward Design 2 with the
8 in strip and reversed offset, it gave 4,630.569 kip against 3,860.157
kip from order 36 with degrees 6/7. The load error against split 10/28
was 19.97% despite an accurate pickup.

I repeated all 70 with the wider field and the faster assembly. The
largest change from the earlier common solver was less than 0.000001 kip.
All loads passed. The same seven section checks still needed meridian
refinement. A successful fixed timing on one drawing cannot justify a
default for this set.

### Can two wider fields catch the misses?

On this development set, yes. The [load check](../../src/tensyl/shells/analysis/linear_guard.py)
uses the [two-sided test](PLAN.md#3-find-the-first-buckle-including-modes-we-did-not-predict).
For each trial the [driver](windows.py) builds two fresh linear preloads,
first at order 24 and degrees 4/4, then at order 36 and degrees 6/7.
Both include panel support. Keep the order-18 result only if each larger
space bounds the load within 0.1%, shortening and pickup agree within
0.5% and all three sections and reactions balance within 0.001 kip.

A successful Cholesky factor at zero and at the lower load is required
in each real phase. A failed or ambiguous pivot sends the drawing back
to the direct search. The transferred mode needs negative work at the
upper load beyond dot-product rounding. When that fails, try one inverse
step with the lower factor. The vector supplies an upper bound even
when its shape is a poor approximation. Compare the complete group
separately before drawing conclusions about the buckle.

In the [70 trials](results/assembly/windows.jsonl), each wider field
caught all 30 load misses. At order 36 the first failed phases were
0 on 25 drawings, 1 on one, 2 on three and 3 on one. Checking only
the periodic sector would have missed five rejections. All 40 upper
witnesses passed on transfer. The split load enters only after selection.

* 35 kept the cubic result. The largest load difference from split
  10/28 was 0.0901%.
* 28 used a full search on the last preload. Their largest difference
  was 0.00654%. These are fixed order-36 results with direct bounds.
  They still need their own wider comparison.
* Seven withheld a result because the axial force missed tolerance,
  including the 8 in reversed strip. Two of these also failed the load
  check. Refine the meridian before using their section readings.

#### How long do both checks take?

The [nominal timings](results/assembly/window_timing.jsonl) on `f7bc78c`
include preparation, preload, first search, pickup, reaction, shortening
and both wider tests. Use the same one-thread host and interleaved
protocol as above. The checks themselves took about 95 and 194 ms each.
They cover angular load and readings on 24 elements. They exclude shape
comparison and meridian refinement.

| Ribs | Fresh process, ms | Warm median / p95, ms | Fresh peak, MiB | Accepted warm trials |
| --- | ---: | ---: | ---: | ---: |
| Inward | 585 | 377 / 384 | 410 | 20/20 |
| Outward | 533 | 377 / 383 | 411 | 20/20 |

The [follow-up](fallback.py) takes all 35 rejected drawings from the
first pass. On the seven that failed section balance it doubles the
meridian count first. It checks the direct order-36 result against
orders 42 and 48, with degrees 7/8 and 8/9. All three fields include
panel support. [All 35](results/assembly/fallback.jsonl) passed both
checks. Against fresh split 10/28 on the same mesh the largest load
differences were 0.00654% on 24 elements and 0.00972% on 48. The largest
midspan force error among the seven fell below 0.000086 kip. None of
these checks bounds the change on a finer meridian.

### Can the same drawing carry several compression cases?

On a fixed drawing, four proportional compression cases needed 14
solves together against 56 separately. The [comparison](batch.py)
applied balanced pairs of 1,000, 2,000, 2,680 and 3,000 kip to each
inward Design 1 drawing. Each group ran the complete length, order,
degree and reach checks. Each separate calculation started again from
the drawing. All 16 decisions agreed, including the change from
0.300 to 0.325 in at 2,680 kip. The largest relative difference
in a multiplier was below 9 × 10⁻¹³. Both bounds, pickup, two
axial force readings, section totals and reactions also agreed.

| Width, in | Gauge, in | First load, kip | Four separate searches, s | Shared search, s |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.300 | 2,671.858 | 33.72 | 8.27 |
| 4 | 0.325 | 2,692.330 | 32.88 | 8.27 |
| 2 | 0.325 | 2,934.685 | 42.24 | 11.60 |
| 6 | 0.325 | 2,427.793 | 41.70 | 9.56 |

The [raw comparisons](results/fold/batch.jsonl) total 150.54 and
37.70 seconds. These are single traversals, with some tests running
concurrently. Repeat the timing on an idle host before applying the
speed rule. Each change of gauge or width started a fresh group.
No comparison reuses a factor on a different section.

For the [paired timing](batch_time.py) use fresh interpreters on the
nominal drawing, discard the first pair in the shared process and time
five passes through the four drawings. Reverse their order on alternate
passes and alternate which method runs first. Each of the 20 pairs
compares the same drawing and four loads. The confidence interval
resamples whole pairs. The target is twice the throughput on this
mix. Five measurements on any one drawing cannot establish its own
timing margin.

At `93bd5ba` the [twenty warm pairs](results/fold/batch_time.jsonl)
gave the same decisions and matched readings within the comparison
tolerances on all 80 cases. The shared searches took 171.79 s in total
against 686.19 s. With 14 solves per group against 56 separately,
the median time ratio was 0.25038, with paired 95% interval
0.24972–0.25276. That is **3.99 times the throughput** on this mix.

| Method, four loads | Cold, s | Fresh peak, GiB | Warm median, s | Warm 95th percentile, s |
| --- | ---: | ---: | ---: | ---: |
| Shared | 10.23 | 1.61 | 8.34 | 9.34 |
| Separate | 33.47 | 1.55 | 33.31 | 37.38 |

Both processes retained the Numba disk cache. The peak is for the
whole process, including the larger degree checks and meridian
refinements. I ran one solver process at a time with one thread.
These timings exclude the separate mode group study.

The [internal sweep](../../src/tensyl/shells/analysis/linear_sweep.py)
takes the first case as the reference increment. For a positive load
ratio α, the linear displacement, resultants and geometric stiffness
scale by α. Both bounds of the first multiplier divide by α. Pickup
and the relative tests are unchanged. A budget stop leaves every case
unresolved. Require identical end conditions, fixed displacement or
resultant probes and compression alone. This argument does not apply
to a pressure preload, imposed strain, thermal history or change of
drawing. The next comparisons still need independent mode groups.

## Does residual work pick a useful group?

The [small-mesh test](results/separated/mark.jsonl) starts at order
12. It transfers the preload and all modes through a 0.1% window plus
a witness in each phase. The largest [incremental work](../../docs/validation/wavelet-lands.md#which-detail-should-i-try-next)
score picked six more orders on all three drawings. The table records
the decrease in first load in kip after a fresh search in each space.

| Four elements | Orders | Stock | Panels | Higher degrees | Stock and panels |
| --- | ---: | ---: | ---: | ---: | ---: |
| Inward 1 | 6.4674 | 0.0012 | 1.5618 | 1.1942 | 1.5630 |
| Outward 2, reversed 8 in | 6.5920 | 0.0007 | 1.3254 | 1.0248 | 1.3261 |
| Inward 3, 6 in | 55.9424 | 0.000004 | 8.9777 | 6.5620 | 8.9777 |

The stock-only trial on Design 3 could not certify the paired mode
in five searches. A fresh unrestricted solve supplied the tabulated
load. The rejected search remains in that row. The largest relative
disagreement between the Schur correction and a direct band solve
was 1.24 × 10⁻¹¹. The elastic adjoint predicted the change in N11 at
the strip center within 5 × 10⁻⁹ lbf/in. These are calibration solves.
The dense comparison uses a limit of 2,400 free coordinates per family.

## What did the angular selector actually choose?

This is the [wavelet experiment](EXPERIMENT.md). The primary calculation
uses the polynomial trials above.

I started with the six known drawings where the order-24 fitted
calculation missed the 0.1% load tolerance. The selector in
`selection.py` sees only the drawing. It first solves two larger
problems with degree 8 on the stock, 9 on the panels, all first-level
child details and orders 42 and 48. It requires their load intervals
and pickup to agree. It then tests candidates in increasing order of
preload width against both larger solutions. Every test repeats
equilibrium and all phase searches. The tolerances are 0.1% in load
and 0.5% in pickup at the midpoint of the strip. A missing bound, a
failed search or an exhausted budget leaves the choice unset.

| Design 3, 24 elements | Width (in) | Gauge (in) | Order 24 error | Selected order 30 error |
| --- | ---: | ---: | ---: | ---: |
| Outward, offset fraction 0.25 | 2.5 | 0.275 | 0.10922% | 0.01205% |
| Outward, flush | 4 | 0.325 | 0.11781% | 0.01283% |
| Inward, flush | 6 | 0.150 | 0.10516% | 0.01259% |
| Inward, flush | 6 | 0.200 | 0.11910% | 0.01158% |
| Inward, flush | 6 | 0.325 | 0.15129% | 0.02306% |
| Inward, flush | 6 | 0.400 | 0.21738% | 0.01777% |

The selector rejected order 24 in all six cases. It chose the next
harmonic pair before reaching a child detail. The table uses split
10/28 only after the decision. The large searches spent 89–91% of
the total time on these drawings. This is too expensive for automatic
sizing. In the other five trials the selector kept order 24, including
the wide strip, runout and both partial strips. These are fixed-meridian
load and pickup decisions. They do not test completeness of the mode
cluster or the lengthwise mesh. The complete search histories in
`selection.jsonl` include the rejected trials and both larger searches.

## Can the two sides rotate together?

The [edge map](../../src/tensyl/shells/element/joint.py) uses the same
normal as a circumferential joint after exchanging the along-edge and
transverse directions. At zero motion the two independent slope
differences are both in the tangent plane. At finite rotation the
transverse normal slopes can differ while the two physical normals
agree. The [tests](../../tests/test_joints.py) compare deformed
area vectors and the force derivative for an eccentric section with
a thermal mismatch. Dropping the force times the second derivative
of the constraint fails the mixed work check. The original stepped
wall tests still carry 200 kN in tension and 90 kN m in torsion.

### Can the plane hold along the full bond?

The [finite strip assembly](finite.py) uses the [panel tangent
plane](../../docs/theory/shell-energy.md#how-to-keep-the-plane-between-nodes)
to correct the radial derivative inside each half of the land.
The correction must vanish at midwidth and carry the required slope
on the edge, even between meridian nodes. A constant support for the
whole correction would leave a crease where the meridian curvature
jumps. The part left after interpolating the two nodal values therefore
loses its support at the ends. I split the integration at the new break.

The [tests](../../tests/test_bond.py) compare normals on both edges at
77 stations per element, including a change of element length. They
check the spatial derivatives, the two first variations, mixed work
with thermal mismatch, the assembled tangent and the signed reaction.
The linear stiffness at rest agrees with the original strip to the
test tolerance of 10⁻¹¹ relative.

The [35 nonlinear equilibria](results/finite/balance.jsonl) include
separate changes of quadrature, harmonic order, degree and meridian
mesh. For [two centered tension tests](../../docs/validation/wavelet-lands.md#does-the-finite-strip-balance)
the exact axial stretch reproduced the applied 200 kN within 0.001 N.
I initially applied that formula to isotropic thermal expansion too.
That omitted the restrained hoop expansion at the clamped end and
missed by up to 879 N. The `heated` rows retain that comparison.
The `thermal` rows use an axial expansion coefficient only.

With a 2 mm offset I compared the clamp moment with the moment of
the applied end traction about the displaced section. Across seven
meshes the greatest relative imbalance was 1.70 × 10⁻⁸ in bending
and 3.90 × 10⁻¹⁰ in twist. The first radial harmonic in bending
changed from −0.131772 mm on two elements to −0.129789 mm on 16.
The reference solves an equilibrium with no pressure. The installed
sharp land still rejects a nonlinear solve. These end checks have a separate local comparison.

### Do the two sides transmit the same force?

I applied [virtual work at the edge](../../docs/theory/shell-energy.md#what-work-crosses-the-seam)
to the two material traces independently. I averaged over 200 mm of
reference length at nine stations from 213 to 1,787 mm, at each of
the two edges. All readings use the same direction of increasing
azimuth. Each [initial trial](results/finite/seam.jsonl) and
[refinement](results/finite/wider.jsonl) retains both force vectors
and signed couples. The [comparison](seam.py) reports the largest
norm of the force difference and the largest absolute couple
difference, locating each separately. I checked a uniform radius
increase against the analytic hoop force and moment, including the
lever arm of the 2 mm offset.

In the two centered tests the maximum across-edge force difference
was below 5 × 10⁻¹¹ N/m. The normals agreed to 5 × 10⁻¹⁶ in vector
norm over all 59 trials. A correct normal alone says little about
the accuracy of a stress.

| Case | Elements / order / degree | Largest force difference, N/m | Station, m | Azimuth, rad | Largest couple difference, N m/m |
| --- | --- | ---: | ---: | ---: | ---: |
| Heating with hoop expansion | 128 / 48 / 10 | 1.2901 | 0.213 | 0.117 | 0.002595 |
| Twist | 128 / 48 / 10 | 0.3017 | 1.787 | 0.317 | 0.000678 |
| Bending | 64 / 36 / 10 | 0.2785 | 1.787 | 0.117 | 0.000231 |

At 16 elements, order 12 and degree 6 the force differences were
3,417, 178 and 846 N/m respectively. I halved the one-sided angular
difference step from a maximum of 0.10 mm to 0.05 mm and raised the
axial rule on each piece from eight points to twelve. The change in
any force component was below 0.00001 N/m on all three final meshes.

For example, the largest twist discrepancy has radial readings of
+6.238 and +6.540 N/m, even though the simultaneous axial readings
agree to 0.01 N/m at about 14,653 N/m. Keep the small component open
where it governs. The last three rows in the table are comparisons
of finite averages, with no point claim at the cut. No line load was
applied directly on a seam.

### Does twist need a longer mesh or a higher degree?

On 96 elements at order 48, raising the polynomial degree from
10 to 12 reduced the largest force difference from 0.301 to
0.047 N/m. With degree 14 it fell to 0.031 N/m. The [eight further
equilibria](results/finite/radial.jsonl) also show why I stopped short
of accepting the radial component.

| Elements | Last harmonic | Degree | Points per correction interval | Largest force difference, N/m | Radial panel / stock there, N/m |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 96 | 48 | 12 | 8 | 0.04727 | 6.2390 / 6.1920 |
| 96 | 48 | 14 | 8 | 0.03062 | 6.2392 / 6.2680 |
| 96 | 48 | 16 | 8 | 0.03447 | 6.4382 / 6.4719 |
| 96 | 60 | 16 | 8 | 0.03445 | 6.4382 / 6.4719 |
| 128 | 60 | 16 | 8 | 0.04019 | 6.2392 / 6.1997 |
| 96 | 48 | 16 | 16 | 0.03443 | 6.4382 / 6.4719 |
| 96 | 48 | 16 | 24 | 0.03443 | 6.4382 / 6.4719 |
| 96 | 48 | 18 | 24 | 0.03939 | 6.2375 / 6.2751 |

All maxima are at 1.787 m. The governing edge alternates between
0.117 and 0.317 rad. Check the same edge when comparing components.
At 0.317 rad the signed panel minus stock radial difference went
from +0.047 to −0.029 to +0.034 N/m at degrees 12, 14 and 16.
Raising the correction integration rule from 16 to 24 points moved
the maximum norm by less than 2 × 10⁻¹⁰ N/m. The small radial reading
still moves by more than 0.5% across the seam. A plateau in the
quadrature test alone cannot close it.

### What jump should a loaded edge carry?

I applied a [constant dead axial force](seam_load.py) of +5,000 N/m
at the first edge of each of six lands. The displacement there is
common, so the external work uses its value once. With azimuth
increasing from the panel to the land, the difference of panel and
land forces must equal the applied force. The other edge has zero
applied force and neither edge carries an applied couple.

In [all seven calculations](results/finite/line.jsonl) the start
reaction was −60 kN. On four elements the largest local imbalance
was 507 N/m. On 64 elements with degree 10 it fell below 0.17 N/m
at orders 36 and 48. The largest remaining loaded-edge imbalance
was centered 213 mm from the clamp on both meshes. The unloaded edge
balanced to 0.083 N/m. The regression reverses the load as well.

## Does the cap carry the pressure on its deformed area?

For the [finite cylinder](finite.py) I applied uniform pressure to
the datum, including both planar caps. Over each half land I integrated
the change in pressure potential when the bond correction moves the
surface. Include the variation of the normal and the second derivative
of the correction in the tangent. The start stays clamped. The loaded
cut can expand around the hoop and translate axially as a plane.

To check that potential I [integrated the work directly](pressure.py).
Use the cross product of the two deformed surface tangents for the skin
and the signed planar area integral around each cut for the caps.
A random admissible variation has one metre of uniform axial motion
at the free end. Summing the work on the three surfaces must reproduce
the pressure part of the residual applied to that variation.

| Pressure, kPa | End area, m² | Cap thrust, N | Change in length, mm |
| ---: | ---: | ---: | ---: |
| −20 | 3.141280 | −62,825.59 | −0.042426 |
| +100 | 3.143138 | +314,313.83 | +0.211961 |

The table uses 32 elements, order 36 and degree 8. At +100 kPa
the undeformed area would give +314,159.27 N. The axial reaction
at the start stayed below 0.000001 N. Pressure acts on the whole
closed surface. The thrust on a single cap is an internal transfer.

The first integration check used twelve points on each piece in
both directions. At order 36 the difference was 1.09 × 10⁻⁵ of
the cap work. Increasing the independent rule to 18 points along
the length and 48 around each piece brought the largest difference
below 3 × 10⁻¹⁰. I kept [both readings](results/finite/pressure.jsonl)
and repeated the finest solve with twice the meridian quadrature.
On eight elements I compared one and four pressure increments
and added 90 kN m of torque in a separate trial for each sign.

The [mixed tangent test](../../tests/test_bond.py) uses a perturbed
state to exercise the nonlinear lift. At six meridian points the
difference from the derivative of direct surface work was 2.4 × 10⁻⁶
relative. At twelve points it fell below 10⁻⁷ for both steps tested.
The finite strip reference still excludes offsets of the pressure
face and gradients. These equilibria give no external pressure limit.

## Should the polynomials follow a taper?

On the ellipsoid, fixing the angular interval at its midlength position
cost 0.118% in load work. Giving each node its own fixed interval cut
that difference to 0.027%. Both trials integrate to the drawn edges
at every station. Only the displacement field changes.

The [comparison](moving.py) uses six strips of 14 mm sheet at a
−2 mm offset on a 10 mm wall. Over the drawing parameter from zero to
one, the center moves 0.08 rad and the strip widens from 180 to 220 mm.
The angular span is width divided by the local radius. The start is
fixed. The only free end coordinate is uniform axial translation.
Apply −1 MN at that end and a radial load of (20 kN/π) cos(6θ) per
radian at the middle station. Project the radial load onto the local
polynomials as well as the harmonics.

The table compares applied force times final displacement, twice the
strain energy. Each [trial](results/moving/edges.jsonl) uses degree 8,
orders 0, 6, 12, 18 and 24, and 128 elements for this comparison.
Differences use the moving interval as denominator. With nodal
intervals, the value and slope coordinates at a node use the same
angular function in both incident elements.

| Profile | Moving, J | Fixed at middle | Fixed per node |
| --- | ---: | ---: | ---: |
| Cylinder | 442.189 | −0.00096% | −0.00009% |
| Increasing radius | 534.199 | −0.00206% | −0.00009% |
| Decreasing radius | 533.105 | −0.00527% | −0.00007% |
| Sphere between two cuts | 1,584.112 | −0.01613% | −0.00084% |
| Ellipsoidal head with an open cut | 1,487.968 | −0.11760% | −0.02714% |
| Knuckle | 287.547 | −0.04573% | −0.00182% |

The mesh still matters more on both heads. At order 24 the work on
the ellipsoid changed 0.14446%, 0.07543% and 0.03917% on successive
doublings to 1,024 elements. At 128 elements on the sphere, raising
the order from 24 to 36, 48 and 60 changed the work by 0.12311%,
0.02597% and 0.00972%. Across 207 equilibrium comparisons the
largest departure from +1 MN at the start was 0.00024 N. No pole,
sharp slope jump or instability enters this comparison.

For each profile I differentiated the work on four elements with
respect to center, physical width, sweep and width taper. A complex
step moves the integration limits, the evaluation points, the
basis and the load together. The centered differences at a step of
0.0001 in each drawing coordinate agreed to 3.5 × 10⁻⁷ relative
or better. The archive also gives steps of 0.001 and 0.00001.
[Regressions](../../tests/test_moving_support.py) check the full
matrix in the Fourier limit, rotation through the integration points,
the interior limit at a moving edge and derivatives on a cubic profile.

## How much of the length needs local polynomials?

Stopping the local field at the two ends of a short pad lost 70%
of its contribution when I applied the radial load near the other
end of the shell. The loss was only 0.0042 J in 551 J. Total work
alone would have missed it.

I used the increasing-radius frustum and the same load pair as in
the [moving support comparison](#should-the-polynomials-follow-a-taper).
The [runout](runout.py) occupies the first five eighths of the part.
The middle pad runs from 7/16 to 9/16. For the remote load I put
the pad between 3/16 and 5/16 and moved the radial load to 7/8.
All limits are meridian nodes. The material stays put while the
displacement field grows.

Each new interval retains every active Hermite coordinate and adds
values and slopes at interior nodes. Both vanish at an artificial
boundary. At that node I applied the common displacement to the end
forces and couples of the two elements separately. Across [60 trials](results/moving/runout.jsonl)
the largest difference in transmitted work was below 8 × 10⁻¹¹ J.
I also checked that the loss of work equals the elastic quadratic
form of the difference from the solution with polynomials everywhere.

At 128 elements, order 24 and degree 8, the table uses the work
gained over Fourier alone as the denominator. The last column extends
the local field by 1/16 of the part length past each interior end.

| Drawing | Full gain, J | Lost at the material ends | Lost with extension |
| --- | ---: | ---: | ---: |
| Runout | 0.053368 | 4.31% | 0.00164% |
| Midlength pad | 0.013489 | 27.20% | 0.02196% |
| Remote load | 0.006001 | 69.89% | 0.03477% |

On the pad the extension retained 7,789 of 10,669 free coordinates.
The comparison forms every element matrix before restricting the
solve. It establishes no assembly speedup or stress tolerance near
the end of a pad.

## Does a smaller polar cap change the answer?

A 200 mm strip cannot reach the pole of a sphere at constant width.
I ended each of six strips at quarter points on the meridian of a
sphere of radius 1.5 m. The stock occupies the middle half. The
polynomial amplitudes extend past the two ends, with both value and
slope zero where the Fourier cap starts. The [polar comparison](polar.py)
never evaluates the strip aperture on the cap or a strain on the axis.

At +100 kPa, 128 elements and order 24, shrinking each cap from
one quarter to one eighth of the meridian changed the increase in
polar diameter from 231.366 to 231.338 µm. Shrinking again to
one sixteenth changed the increase by less than 0.000001 µm.
Reversing pressure reversed both displacements and preserved the
work. The axial coordinate fixed to remove translation carried less
than 0.000002 N across [all 29 trials](results/moving/poles.jsonl).

The small cap effect says little about the angular order. Here the
cap occupies one sixteenth and the meridian has 128 elements.

| Highest order | Increase in polar diameter, µm | Mean outward motion at equator, µm | Applied force times final displacement, J |
| ---: | ---: | ---: | ---: |
| 12 | 233.891 | 112.545 | 320.900 |
| 24 | 231.338 | 113.598 | 321.927 |
| 36 | 230.452 | 114.195 | 322.467 |
| 48 | 230.252 | 114.381 | 322.628 |
| 60 | 230.209 | 114.431 | 322.669 |
| 72 | 230.199 | 114.443 | 322.680 |

At order 72 the last two doublings to 512 elements each changed
both displacements by less than 0.001%. The [tests](../../tests/test_moving_support.py)
also remove the material contrast and check the uniform sphere,
including the bending work of dilation, at both pressure signs.
For orders 0, 1 and 2 the tests impose the Cartesian limits on
both ends independently, including a transverse shift, tilt and
the first derivative of a transverse extension. No calculation
here covers an apex or a sharp curved bond.

## Can a v2 meridian carry the same load in the common solver?

The two paths now use the same cubic Bézier geometry. The
[comparison](../../tests/test_drawing.py) starts with seven control
points, including a change in curvature at the shared knot. I used
two shell parts for the common solve. They share a displacement
and tangent there. Subtract the axial coordinate at the start of
each piece before positioning the parts in the assembly. Keep the
radius, datum and signed curvature.

With eight meridian elements, a clamped start and +1,000 N on
the other cut, the full circle gave 0.870691 µm axial motion.
The common solve gave 0.870683 µm. The v2 load acts on one end.
The common axial pair includes −1,000 N at the start. Including
that applied end load in the reported support balance recovers
the same −1,000 N reaction. Both areas were 12.721637 m².
This compares an axisymmetric linear pull. No history changed
solvers.

The [geometry checks](../../tests/test_geometry.py) include a
radius minimum between stations, a band that overlaps there, a
corner and a sharp apex. The [rigid motion checks](../../tests/test_rigid_rotation.py)
now include a cubic on uniform and clustered nodes. A nonzero
pressure offset on a cubic still needs a check of curvature extrema
inside each span. The common solver rejects that combination.

## Do the same polynomials work through a ring?

A closed tank can translate as a whole. Holding that translation for
the solve must cost no force. With three lands, the axial reaction
stayed below 10 µN under both −20 and +80 kPa. The explicit ring
balances met the same limit. End domes and cylinder agreed in force
and moment with the shared nodes. The heated barrel comparison adds
8 K, a 700 N m bending moment, 230 N m torque and a 3 kN pull. It
checks the support actions about the same datum at degrees 4/4 and
5/4. The nine local functions in one sector at 4/4 each need one
real coordinate. Packing the last one as the real part of a complex
amplitude preserves the complete displacement and the work at the ring.

For the common dome, the liquid level is fixed at 7/6 m, density
900 kg/m³ and acceleration 9.81 m/s². With both gas pressures at
150 kPa the computed volume was 3.1429210604 m³ and the base
carried 27,748.85004 N, equal to the liquid weight. Raising degree
from 4/4 to 6/7 moved that reaction by less than 3 µN. Changing the
second pressure by ±5 kPa reversed the pressure on the dome. Two
centered differences of the applied forces reproduced the pressure
tangent to one part in a million for a displacement that moves the
last polynomial as well as the Fourier terms.

On the cylinder with three short doublers, differentiating a fixed
array of coefficients initially gave the wrong sign for the angle.
QR had changed pivots. I now align the nearby local functions by the
orthogonal factor of their weighted overlap and transform residuals
by virtual work. The Fourier terms and separately constrained slopes
stay in their own spaces. For the closed cylinder under +200 kN the
axial resultant at u = 0.34, θ = 0.49 rad changes by −130,865 N/m
per radian of span and +2,832 N/m per radian of rotation. Direct and
adjoint calculations on both assemblies agree with fresh solves
within 0.02%. A change of support topology stops the derivative.

The automatic cap search also keeps the supplied fit. Under −10 kPa
it rebuilt the path through orders two and three. Each sample tested
one further order, retaining all nine local functions. The result is
a tested bound. It supplies neither a first loss nor a bracket.

The checks in `tests/test_shell_equivalence.py`, `tests/test_stage_fluids.py`
`tests/test_stage_capability.py` and `tests/test_patterned_stage.py`
use the continuous, rounded edge
field. The sharp finite bond still needs a separate liquid work test.

### Where does the cap turn?

A 2 mm spherical cap of radius 1 m has a clamped rim at a half
angle of 0.16 rad. A single strip of thickness 2.05 mm covers
0.25 rad from 30% to 85% of the meridian. The [pressure test](cap_path.py)
applies external pressure on the open cap. Each comparison starts
at zero, holds the field fixed through the Newton solves and
bracket, and continues three steps past the event. The direction
of travel matters at a turn. The pressures at the two ends of the
bracket can be almost equal even as the modal work changes sign.

| Meridian elements | Last harmonic | Land and panel degree | First turn, Pa | Highest harmonic flagged |
| ---: | ---: | ---: | ---: | --- |
| 5 | 3 | 4 | −256,727.252 | Yes |
| 5 | 5 | 4 | −256,550.469 | Yes |
| 5 | 7 | 4 | −256,549.794 | No |
| 5 | 9 | 4 | −256,549.802 | No |
| 5 | 7 | 5 | −256,549.795 | No |
| 10 | 7 | 4 | −256,334.930 | No |
| 20 | 7 | 4 | −256,320.294 | No |

Raising the cutoff from seven to nine or increasing degree to
five moved the turn by less than 0.01 Pa. Doubling the meridian
mesh moved it by 215 Pa, then by 14.64 Pa on the next doubling.
On the last two meshes the sampled peak switched between π/2 and
3π/2. These positions are mirror images about the doubler. Keep
both as candidates when placing a probe. The [search records](results/finite/cap.jsonl)
include both ends, modal work, failed corrections and the peak
location. The five-element comparisons show why a small angular
change alone cannot certify this load.

## Which v2 cases can we compare directly?

The [internal comparison](../../src/tensyl/study/drawing/common.py)
builds an explicit ring assembly from a resolved drawing. Use the
same material at the reference temperature, wall datum, cut restraint,
cavity and ring radius. An action per unit length times its loaded arc
length gives the amplitude in the common solver. For a harmonic action
per radian multiply by 2π and keep its order and phase. Reactions here
are integrated around the ring.

On the packaged interstage I compared the 1 kN payload with and without
its order-one eccentric load. Both calculations returned +1 kN at the
skirt. With 150 kPa in the aft cavity, changing forward pressure from
145 to 155 kPa reversed the common dome differential from −5 to +5 kPa.
The skirt lip displacement difference fell from 2.1% at eight angular
intervals in v2 to 0.31% at sixteen. The axial reaction under the sealed
pressures alone was below 1 µN.

A second drawing has two 1 m long cylinders. On the first cylinder
three 15 mm thick strips replace 10 mm stock. Each spans 0.20 rad and
the first is centered at 0.05 rad across the angular origin. Under a
1 kN pull, radial motion of the free end at zero angle went from
186.806 to 199.646, 200.677 and 200.694 nm as I increased the v2
angular count from 16 to 32, 64 and 96. The common solution with
degrees 6/6 gave 200.685 nm at order 12 and 200.676 nm at orders
24 and 36. A comparison at the coarsest v2 setting would have missed
by more than 5%. I also checked an offset spring between cylinders of
radii 1 and 0.97 m. Both cuts carried the same total pull after the
per-length conversion on the smaller circle.

These [regressions](../../tests/test_drawing.py) cover independent
mechanical cases. A variable wall, full circumferential band, internal
attachment station, branch restart, temperature gradient or stability
request needs more work before it can change solvers. Keep the v2
reports, histories and installed routing intact.

### Does a temperature field give the same thermal load?

I used a cylinder with the reference temperature at 290 K and the
whole wall at 240 K. Prescribing the field and conducting between
two ends held at 240 K gave the same displacement. Young's modulus
rose from 70 to 74 GPa. Integrating the expansion coefficient from
22 to 12 µm/(m K) over that cooling gave a free extension of −0.00085.
Both paths include the [change in natural curvature](../../docs/user-guide/drawings.md#expansion-and-strength)
and the quadratic part of the membrane strain. For this comparison
I pass the integrated thermal resultants divided by the signed
temperature change. That section belongs only to this temperature.

The first linear comparison missed radial motion by 0.085%. The
explicit rings included initial thermal stress in the elastic stiffness.
[Using the unloaded stiffness](../../docs/theory/branched-shells.md#thermal-load-on-a-linear-ring-assembly)
brought the tip displacements within 0.05%. With constant section
properties, doubling the temperature change now doubles the linear
response on plain and landed cylinders.

On a nonuniform thermal mesh I also tested interpolation across zero
angle, both faces of an imperfect ring and the heat balance. In the
series test the two sides of the joint were 133⅓ and 166⅔ K.
The structural comparison still rejects nonuniform fields. Averaging
those temperatures would change the thermal load.

## What remains experimental

The runout, short pad and partial wide strip in `localized.jsonl`
use the rounded bond and order 24. At fixed mesh, increasing degree
from 6/7 to 8/9 moved the partial wide strip from 4,056.976 to
4,056.570 kip. Two levels in the stock alone gave 4,056.935 kip.
One level everywhere gave 4,056.511 kip. This warns against refining
only the stock. These are prescribed trials. A selector still needs
to account for the panel, competing modes and the meridian.

The reservation in `continuous.jsonl` records seed 20261225 and input
digests for ten barrels, ten curved tapers and ten eccentric interstages.
On 26 December the owner removed cutouts and interrupted welds from
scope and chose further work on assembly speed. The first twenty digests
still match `reserved.jsonl`. The final ten replace the retired joint
drawings with payload, eccentricity and conductance changes on an intact
mounting ring. Neither set of ten has been solved.
Only input validation has run. The generator includes a nearly uniform
strip, a narrow strip, a short runout and wide reversed offsets near
competing families. A family crossing is a hypothesis until checked.
Freeze the selector, timing margin and requested readings before
solving these drawings.

## Study inventory before routing changes

| Existing input or operation | Conventions and readings to preserve | Owner tests under `tests/` |
| --- | --- | --- |
| Python wall preparation and v1 `section` | SI, section forces, member stress, base install without solver imports | `test_study_run.py`, `test_inspection.py` |
| v1 `tank`, `bend`, `cap`, `hydrostatic` | SI, pressure internal minus external, cap thrust, moment, reactions and history | `test_study_input.py`, `test_study_capture.py`, `test_study_paths.py` |
| v1 `lands` | in and lbf, signed compression, pickup, adjacent limits and proportional stability | `test_study_paths.py`, `test_inspection.py` |
| v1 `stage`, `sleeve`, `patterned` | SI, ring sides, signed pressure faces, patterned pad actions, restraint extraction | `test_stage_study.py`, `test_stage_restraint.py` |
| v2 `interstage`, `taper` | SI, continuous ties and springs, material temperature, heat flow, staged pressure and branch restart | `test_drawing.py` |
| Saved files, CLI, inspection and unsupported cases | Source units, named probes, modes, failure diagnostics and distinct following jobs | `test_study_capture.py`, `test_study_run.py`, `test_inspection.py` |
| Unsupported v2 geometry and welds | Reject at input before solving | `test_drawing.py` |

Study routing stays fixed. The new geometry, ring and pressure
checks cover selected drawings. They leave the sharp finite bond on
curved shells, material temperatures, restart histories and the
complete sizing comparison open.

## Replay

Run from the repository root. Each JSON Lines driver writes to standard
output. Use a separate directory for new results. The archive uses
Apple M5 Pro, Python 3.12.13, NumPy 2.5.1, SciPy 1.18.1, Numba 0.68.1
and Polars 2.2.0. Timings embedded in the accuracy sweeps include other
work on the machine.

```bash
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
uv run --locked --extra solver --group reference python tests/reference_taper.py --profiles
for suite in sweep uniform
do
    uv run --locked --extra solver python -m benchmarks.wavelet.integration "$suite"
done
for suite in production references gap verification cylinder localized bond selection reserved
do
    uv run --locked --extra solver python -m "benchmarks.wavelet.$suite"
done
for suite in narrow conditioned refine sections budget circle
do
    uv run --locked --extra solver python -m benchmarks.wavelet.rechecks "$suite"
done
uv run --locked --extra solver python -m benchmarks.wavelet.timing
uv run --locked --extra solver python -m benchmarks.wavelet.assembly groups
uv run --locked --extra solver python -m benchmarks.wavelet.assembly sweep
uv run --locked --extra solver python -m benchmarks.wavelet.assembly timing
uv run --locked --extra solver python -m benchmarks.wavelet.assembly_score
uv run --locked --extra solver python -m benchmarks.wavelet.assembly_score mirror
uv run --locked --extra solver python -m benchmarks.wavelet.assembly_score fold
uv run --locked --extra solver python -m benchmarks.wavelet.windows sweep
uv run --locked --extra solver python -m benchmarks.wavelet.windows timing
uv run --locked --extra solver python -m benchmarks.wavelet.fallback
uv run --locked --extra solver python -m benchmarks.wavelet.length
uv run --locked --extra solver python -m benchmarks.wavelet.length remaining
uv run --locked --extra solver python -m benchmarks.wavelet.length retry
uv run --locked --extra solver python -m benchmarks.wavelet.length automatic
uv run --locked --extra solver python -m benchmarks.wavelet.length audit
uv run --locked --extra solver python -m benchmarks.wavelet.polynomials
uv run --locked --extra solver python -m benchmarks.wavelet.polynomials audit
uv run --locked --extra solver python -m benchmarks.wavelet.polynomials cubic
uv run --locked --extra solver python -m benchmarks.wavelet.polynomials peaks
uv run --locked --extra solver python -m benchmarks.wavelet.end_force
uv run --locked --extra solver python -m benchmarks.wavelet.finite_check
uv run --locked --extra solver python -m benchmarks.wavelet.seam
for load in heated twist bend
do
    uv run --locked --extra solver python -m benchmarks.wavelet.seam "$load"
done
uv run --locked --extra solver python -m benchmarks.wavelet.seam audit
uv run --locked --extra solver python -m benchmarks.wavelet.seam radial
uv run --locked --extra solver python -m benchmarks.wavelet.seam_load
uv run --locked --extra solver python -m benchmarks.wavelet.moving
uv run --locked --extra solver python -m benchmarks.wavelet.runout
uv run --locked --extra solver python -m benchmarks.wavelet.polar
uv run --locked --extra solver python -m benchmarks.wavelet.pressure
uv run --locked --extra solver python -m benchmarks.wavelet.cap_path
uv run --locked --extra solver python -m benchmarks.wavelet.batch
uv run --locked --extra solver python -m benchmarks.wavelet.batch_time
uv run --locked --extra solver python -m benchmarks.wavelet.batch_time score
uv run --locked --extra solver python -m benchmarks.wavelet.spatial_check
uv run --locked --extra solver python -m benchmarks.wavelet.datum
uv run --locked --extra solver python -m benchmarks.wavelet.outward
uv run --locked --extra solver python -m benchmarks.wavelet.continuity
uv run --locked --extra solver --group reference python -m benchmarks.wavelet.resolution
uv run --locked --extra solver --group reference python -m benchmarks.wavelet.cost --assembly
uv run --locked --extra solver --group reference python -m benchmarks.wavelet.cost --mirror
for suite in sweep groups cheaper
do
    uv run --locked --extra solver python -m benchmarks.wavelet.circle "$suite"
done
uv run --locked --extra solver python -m benchmarks.wavelet.timing circle
uv run --locked --extra solver python -m benchmarks.wavelet.circle_score
uv run --locked --extra solver python -m benchmarks.wavelet.cost --circle
uv run --locked --extra solver python -m benchmarks.wavelet.condition
uv run --locked --extra solver python -m benchmarks.wavelet.exchange
uv run --locked --extra solver python -m benchmarks.wavelet.mark
uv run --locked --extra solver python -m benchmarks.wavelet.meridian
uv run --locked --extra solver python -m benchmarks.wavelet.meridian automatic
uv run --locked --extra solver python -m benchmarks.wavelet.symmetry sweep
uv run --locked --extra solver python -m benchmarks.wavelet.symmetry wide
for suite in gauges sweep wide
do
    uv run --locked --extra solver python -m benchmarks.wavelet.groups "$suite"
done
uv run --locked --extra solver python -m benchmarks.wavelet.score
uv run --locked --extra solver python -m benchmarks.wavelet.cost
```

`rechecks refine` reads the archived 70 rows. Pass `--sweep FILE`
to use a new run. The untrimmed estimate is a historical failure.
`score` and `cost` read the archived rows. The latter redraws the SVG.
