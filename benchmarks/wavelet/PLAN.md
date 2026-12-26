# Fourier plus local polynomials

**Revised after [peer review](REVIEW.md) · 25 December 2026 · initial plan `e4057de`**

A designer should be able to add a weld land to a cylinder, put a dome on it,
attach a skirt around a complete ring and run the same study. The drawing, loads
and requested accuracy should determine where Tensyl spends the time. The
designer should never have to choose a shell element to make that happen.

**Keep the meridian elements and use Fourier harmonics around the
shell.** At a weld, let the two sides stretch differently while carrying
one displacement and tangent plane. Fit compact polynomials inside the
land and a short way into each adjacent panel. Raise the order or the local
polynomial degree when a wider calculation changes the answer.
Integrate to the drawn edges. Derive equilibrium, stability, recovery
and sensitivities from that field and the same shell energy.

The first deliverable is a compression test on a cylinder with six weld lands,
from a prepared drawing through a checked first load and section readings.
The last is one analysis path for intact shells of revolution in both study
formats. **Scope decision, 26 December 2026.** The owner excluded
cutouts and interrupted welds. Neither requires implementation,
qualification, compatibility routing or timing in this plan. A land
with a different width remains continuous. It tests broken rotational
symmetry without requiring a released weld. Keep the installed defaults in place.

**Current priorities, 26 December 2026**

1. Reduce time to a checked answer. Count every rejected trial, section
   reading and independent search. Compare with the fastest passing
   split polynomial on the same drawing.
2. Refine automatically along the length. Rebalance after every change.
   Keep angular and meridian comparisons separate. A missed section
   force can require another split even when the first load agrees.
3. Account for the roughly 4% shortfall on outward Design 1. Check the
   reflected section and end work, compare prestress before buckling,
   and measure the geometric work on the same displacement. Keep the
   published smeared and detailed drawings separate.

The [wavelet experiment](EXPERIMENT.md) stays outside these milestones.
The main calculation, its independent checks and its stopping rules
use Fourier plus local polynomials.

The [first integration results](EVIDENCE.md) start from `f0a3677`,
which joined `8e77179` and `020f07f`. The common solve now accepts
local polynomials on fitted intervals. It passes the four-element dense
taper comparison.
On the six known order-24 load misses, two wider searches rejected
the first trial and accepted order 30. With reflection symmetry the
wide strip passed two meridian changes through 384 elements for load
and two axial force probes. The [automatic group comparison](EVIDENCE.md#does-the-mesh-change-the-group)
kept all 12 real modes across the last two doublings. The [fixed timing
trials](EVIDENCE.md#did-any-fixed-workload-earn-a-change-of-method)
lost to split on the nominal pair, a single strip and six strips with
one altered. The owner chose further assembly work after reviewing these losses.
The [second fixed comparison](EVIDENCE.md#repeat-the-comparison-after-the-assembly-changes)
met 200 ms on both nominal drawings. None of its comparisons cleared
the 10% rule. The cubic start missed 30 loads in 70 development drawings.
Both [larger fields](EVIDENCE.md#can-two-wider-fields-catch-the-misses)
caught all 30. The nominal medians including both checks were 377 ms
on the 24-element mesh. The [third fixed comparison](EVIDENCE.md#how-much-does-the-mirror-save)
cleared the speed rule on one narrow land, at 85 ms against 127 ms.
Split won on the other three drawings. The two nominal calculations
with wider checks took 341 and 342 ms on 24 elements.
[Reusing reflected work in every phase](EVIDENCE.md#what-changes-when-every-phase-uses-the-mirror)
brought both nominal medians with these two checks to 273 ms.
On the fixed comparison only the single narrow strip cleared the
10% rule. The nominal pair came within 3% of split. With one strip
widened the common solve took 48% longer.

The [lengthwise sweep](EVIDENCE.md#when-should-the-next-solve-change-the-order)
settled the load, two axial force probes, pickup and force balance on
66 drawings through order 36. Four Design 3 drawings needed order 42.
All 70 met the comparison targets by 384 elements.
[Testing the length first](EVIDENCE.md#which-angular-trials-can-wait)
reproduced all 70 final choices in 510 solves, down from 666.
[Seven local checks](EVIDENCE.md#do-the-local-degree-and-reach-change-the-answer)
per drawing brought the total to 1,000 solves. All 70 kept
degrees 6/7 and one eighth of the clear panel capped at π/24 rad.
The largest load change was 0.03180%.
The [separate mode checks](EVIDENCE.md#did-the-last-doubling-preserve-the-mode-on-all-70-drawings)
matched every phase count on the last two meshes. The least squared
radial cosine was 0.99999149.
The [outward
difference](EVIDENCE.md#how-much-of-the-outward-shortfall-comes-from-the-mesh)
remains 4.25% on the refined Design 1. [Sharing the in-plane slopes](EVIDENCE.md#could-a-common-in-plane-slope-account-for-the-gap)
raised the outward load by only 3.02 kip at degrees 12/36.
A [separate spatial shell](EVIDENCE.md#independent-spatial-shell)
agreed with the four tested drawings to 0.011% in load and reproduced
the mode groups. Starting the land at the skin middle instead of flush
with the skin face [reduced the three exterior differences](EVIDENCE.md#does-one-offset-explain-the-three-exterior-differences)
to at most 0.108%. That change worsened the three inward results.
The original STAGS input, load shares and modes are still needed to
confirm the physical offset. Keep the flush geometry unchanged.
The [installed enrichment](../../docs/user-guide/lands.md#resolve-a-bonded-edge)
and the public wall calculations keep their present behavior.

| Milestone | Work | Decision to make |
| --- | --- | --- |
| One checked cylinder | 0–4 | Can the solver choose the right land gauge and find a buckle inside a strip within the time budget? |
| Intact surfaces of revolution | 5–6 | Do the bond, taper, curved head and pole carry the correct forces and moments? |
| Load paths and design | 7 | Do the same choices survive pressure, heat, continuation and repeated sizing? |
| One study workflow | 8 | Can every supported intact drawing be replayed through the shared solver? |

## What would count as a win?

On inward Design 1, increasing the gauge from 0.200 to 0.400 in should
**raise** the predicted buckling load. Plain Fourier through order 48
lowers it by 149.25 kip. The split polynomial calculation raises it by
149.26 kip. At an illustrative 2,680 kip, 0.300 in must fail and 0.325 in
must pass on the specified 24-element comparison. A fast calculation that
chooses the thinner land is a failure.

The [cylinder study](../../docs/validation/wavelet-lands.md) uses the drawings
of [Thornburgh and Hilburger, NASA/TM-2010-216876](https://ntrs.nasa.gov/citations/20110004012).
These are **angular differences** from split 10/28 on the same meridian.

| Calculation | Worst of 46 | Worst of 24 more | Inward nominal, warm |
| --- | ---: | ---: | ---: |
| Existing edge functions, order 48 | 0.270% | 17.666% | 172 ms |
| Adaptive from enriched 24 | 0.038% | 0.352% | 1,546 ms |
| Split degrees 6/14 | 0.00227% | 0.234% | 130 ms |

Adaptive used four additions on the first set and in the timing, three on
the second set. All 46 four-addition runs exhausted the pass budget with
work left. The 24 cases are now known. Use all 70 for development.

**The review changed the starting point.** The new order-36 trial
uses degree 6 on the land and degree 7 on short intervals on the
adjoining panels. Its worst load difference on all 70 was 0.00654%.
Two individual first modes exchanged order. The complete groups matched
on all 70. Split 8/20 reached 0.00139% and used fewer coordinates.
Compare the costs of raising degree, extending support and adding
harmonics against that baseline.

The split calculation is fast and accurate on this pattern. Keep it in the
benchmark suite, including its failed brackets. It shares the shell energy
and gets to put a polynomial boundary exactly on each straight edge. It
checks the angular approximation. It cannot validate the shell theory.
The reason to invest in Fourier is the range of problems we can cover with
one formulation, from smooth pressure sweeps to a localized buckle. We
still have to earn the speed on the landed cylinder.

## What stays common

Let `s` measure distance along the meridian and `θ` the azimuth in radians.
Revolve the curve `(r(s), z(s))`. Its radius, slope and curvature enter the
shell strains and the area measure `r(s) ds dθ`. A cylinder is the simplest
case. A cone, a knuckle and a dome change those coefficients. The unknowns
along the curve keep the existing meridian interpolation.

For each displacement component use one expansion, shown here in complex
notation with conjugate coefficients for a real field.

$$
 u_h(s,\theta)=
 \sum_{n\in H}a_n(s)e^{in\theta}
 +\sum_{e\in E}b_e(s)B_e(\theta)
 +\sum_{i\in P}d_i(s)P_i(\theta).
$$

* The harmonics carry rigid motion, long waves and overall buckling.
  The edge functions `B` supply the admissible one-sided derivatives.
* The functions `P` are polynomials with zero value and slope at their
  ends. They can resolve a smooth but sharply curved buckle within the
  interval. Raising degree preserves those end conditions.
* A smooth axisymmetric equilibrium can use order zero. Its stability
  search must still admit disturbances that break the symmetry.

Use consistent integration of the [strain energy, pressure work and
constraints](../../docs/theory/shell-energy.md) on their respective
physical domains. Count pressure once on the specified face. For conservative
work, differentiate the discrete potential for the residual and tangent. Preserve
the distinction between a fixed-reference linear prediction and first loss
along a re-equilibrated nonlinear path. Recover the same fields on either
side of an edge from the accepted state. No benchmark code belongs in the
library.

| Owner under `src/tensyl` | Responsibility |
| --- | --- |
| `walls`, `shells/drawing` | Datum, ABD, thermal resultants, recovery, physical widths and arcs, supports, cavities and signed loads |
| `shells/element` | Meridian geometry, field derivatives, strains and their first and second variations |
| `shells/system` | Basis, quadrature, constraints, reactions, symmetry and assembled or matrix-free actions |
| `shells/solve` | Factorization, correction, continuation and bounded workspace per worker |
| `shells/results`, `shells/analysis` | Physical readings and evidence, refinement, stability, gradients and sizing decisions |
| `study` | Parse both schemas, prepare the same drawing, preserve units, histories, reports and restarts |

Follow the [existing dependencies](../../docs/background/architecture.md).
A narrow band with shared nodes and a system with explicit rings are two
ways to impose the same mechanics. Keep both. A fast implementation has to
reproduce the physical work of the general one.

## Order of work

Start with 0 and the linear bond in 1. Test one narrow land, one altered
land among six and the frustum before committing to an assembly layout.
Start the independent shell comparisons and study inventory now. Complete
0–4 for linear preload and fixed-reference buckling on closed cylinders
with continuous lands. Include automatic meridian checks and section
resultants. Finish 5 and 6 before extending the adaptive solve to nonlinear
paths in 7. Switch callers in 8 as each capability passes.

### 0. Bring the cylinder study and the verified taper together

Start the integration from the compiled solver containing `33e3db0`
and the joint bandwidth and shift corrections in `d93cbe7` and `5b14fa9`.
Bring over the cylinder study, tests and documentation. Preserve newer
solver changes. Record both parents and rerun the following checks
before introducing any new columns.

- [x] Reproduce the disagreement. On `77974cd` the wider residual is
  0.00154407 against a limit of 0.00001. Tensyl withholds the factor.
- [x] Verify the correction on `33e3db0`. Rows with 169 and 91 active points
  per copy require different treatment of padding. The corrected action
  retains the full rule where necessary. Sector transfer fits the remaining
  angular curvature after copying common harmonics. The wider equilibrium
  check still governs. The dense full circle in `tests/reference_taper.py`
  has 2,663 free coordinates. Its leading reciprocal agrees with the
  cyclic result to 1.32 × 10⁻¹³ relative. The dominant order is 3 and the
  factor is 27.23504 on this mesh.
- [x] Check that the starting points can run together. A temporary copy
  of `33e3db0` with the study and tests from `77974cd` passed 78 focused
  tests and the dense taper comparison. This checks compatibility before
  adding local polynomials to the library. It precedes `d93cbe7`.
- [x] On the combined revision run `tests/test_prestress.py`,
  `tests/test_cyclic.py` and the dense check again. Compare the same
  displacements, first and second derivatives, virtual work, reactions
  and random elastic and geometric tangent products with the cache on
  and off. Repeat after rotation, refinement and a change to one land.

| Frustum input | Value in SI |
| --- | --- |
| End radii and length | 1, 2 and 3 m |
| Skin and land | `E = 70 GPa`, thickness 0.010 and 0.014 m, Poisson ratio 0 and 0.27, land offset −0.002 m |
| Pattern | Six lands of width 0.2 m, angle 0.13 rad |
| Cuts and load | Start clamped, end radial, circumferential and rotation fixed, caps on, zero pressure, axial force −1 MN |
| Search | Linear geometry, fixed enrichment, preload orders 0 and 6, perturbation orders 0 through 6 |

**Exit.** Preserve the dense comparison within the reference script's
10⁻⁷ tolerance for reciprocal and reconstructed mode residual. Preserve
a deliberately under-resolved case that must withhold its factor. Repeat
with local polynomials in step 1 using a dense reference with those same columns.
Do not require 27.23504 after changing the trial space.

### 1. Settle the bond and build one angular field

- [x] On a straight bonded edge share displacement and normal rotation.
  Allow independent in-plane derivatives. Check the admissible trace rank
  in every family after symmetry and restraints. Compare force and moment
  about the same datum under tension, twist and bending. Exchange the split
  and Fourier prestress fields and recompute the modal work to locate
  errors. Repeat after permuting columns **and their constraints**.
- [ ] Begin with the [measured case](REVIEW.md), then compare shorter
  and longer supports. Freeze the reach rule before new drawings. Use
  measured local decay or half-wave and available clear length. A fraction
  of an entire panel scales poorly for a single narrow land. Test physical
  overlap and moving edges on the frustum.
- [x] Use degree `p ≥ 3` on each clamped interval. Zero value and
  slope at each end leave `p − 3` interior functions. The edge
  functions still carry the one-sided derivatives at degree three.
- [x] Recheck conditioning in the actual constrained shell energy.

- [x] Extend `system/angular.py` with a single
  evaluator for values, first and second derivatives, one-sided limits,
  quadrature, loads, transfer and replay. Store edge owner, support, degree,
  scale and phase. Handle wrapping through zero, unequal
  spacing and coincident owners. Group copies only when symmetry permits.
- [ ] Split integration at every material edge and polynomial break.
  Preserve the [physical land integral](../../docs/user-guide/lands.md#integrate-the-physical-boundary).
  Check smooth and piecewise products with an independently refined rule.
  Apply physical constraints before removing dependence. Protect rigid
  motions, traces and retained harmonics. Project out their span and use
  weighted rank-revealing QR on the remainder. Freeze the independent
  columns during differentiation. Report any loss of rank and its physical
  effect. Never silently discard a requested mode.
- [ ] Keep compact functions in physical coordinates for integration. Apply
  the change of basis and its adjoint to coefficients and forces at the
  boundaries of the operator. Test virtual work, nested transfer, rotated
  copies and replay even when the column ordering changes.

**Exit.** Reproduce a cubic, preserve rigid motions and recover the
old fits. Repeat the failed order-96 conditioning cases, then orders
144 and 192 with extra quadrature. Match the prototype on both nominal
cylinders with the *same* columns and constraints before changing the
refinement policy. Compare harmonic order, polynomial degree and reach
at equal accuracy. Include transfer, rejected trials and verification.

### 2. Move the speedup into the common assembly

The nominal inward enriched-48 calculation took 4.62 s on `ea3e16f` and
0.172 s in the special cylinder code. Retime the
compiled solver at the same scope. Extend `system/families.py` and
`solve/lowest.py` from `33e3db0`. They already assemble and bound cyclic
families for the existing basis.

- [ ] In `element/kernel.py` and `system`, precompute the meridian factors
  and angular moments that are constant over an element or repeated section.
  Assemble only overlapping compact supports and the required global-to-local
  blocks. Compare every specialization with direct integration using the
  same strains, section, pressure face, end work and constraints.
- [ ] Carry a varying-radius frustum through each optimization. Compare
  the width derivative, transfer and full-circle virtual work at every
  station. Retain general quadrature when a cylinder shortcut is invalid.
- [ ] Use the smallest sector that preserves the **whole loaded problem**.
  Use independent orders for a rotationally invariant tangent. For `m`
  identical repeats, couple signed orders with the same residue modulo `m`.
  Six lands require families 0, 1, 2 and 3 plus conjugacy for 5 and 4
  for real data. Keep both reflection parities. Without reflection, retain
  complex phases or equivalent paired real blocks. A single asymmetric pad
  or a symmetry-breaking equilibrium can require the full coupled circle.
- [ ] Factor small meridian bands directly. For large coupled cases reuse
  the same tangent products with a preconditioner built from the smooth
  harmonic blocks and overlapping polynomial blocks. Measure the crossover in
  time and peak memory. Use the actual span across joints for the memory
  estimate. Test a single element with a joint at each end. Require the
  same residual checks and report any missing stability bound.
  Keep compiled, chunked smooth sweeps free of new per-design setup.

**Exit.** Check 2, 3 and 6 repeats, an eccentric rotated pattern, one
different land, a pad and an offset ring. Match a full-circle calculation
on every admitted family and retain the symmetry-breaking mode. Reproduce
the old fixed-48 inward load of 2,693.05 kip within 0.02 kip. Do this
before taking credit for a change in the basis.

### 3. Find the first buckle, including modes we did not predict

- [ ] Keep the fixed-reference problem `(K + λG)v = 0` tied to the actual
  linear preload. In `analysis/prestress.py` and `analysis/cyclic.py`,
  retain several low modes per family. Check constraints, scaled residual,
  and a lower and upper load surrounding first loss in each retained block.
  For symmetric conservative systems with positive elastic stiffness, use
  inertia or a verified change of definiteness. Preserve the distinction
  between a direct bound in the retained space and an iterative estimate
  with `bound=None`. A failed iteration or an ambiguous pivot gives no
  sign. For nonsymmetric pressure work retain the [static divergence
  check](../../docs/validation/stage.md#compare-fixtures) with left and
  right residuals. It cannot exclude flutter.
- [ ] Enlarge the **preload** test space separately from the modal space.
  Test omitted orders and compact functions. Rebalance and rebuild `G`
  whenever that check fails. Independently search an enlarged block for a
  lower mode. A missing orthogonal mode can have zero projection on the
  mode we found.
- [x] Test a proposed first load in a larger space **before** ranking more
  local polynomials. For the fixed-reference pencil, build the enlarged elastic
  stiffness `K₊` at the undeformed reference. Rebalance the linear preload
  and rebuild `G₊` from those stresses. Require a positive definite
  constrained `K₊` after removing genuine gauges. A mechanism at zero
  load is a separate failure. Use this test only for a symmetric or
  Hermitian conservative pencil.

For candidate load `λ₀ > 0` and relative tolerance `0 < ε < 1` measured
against the enlarged first load `λ₊`, require

$$
 L=\frac{\lambda_0}{1+\varepsilon}\le\lambda_+\le
 U=\frac{\lambda_0}{1-\varepsilon}.
$$

Check positive definiteness of `K₊ + L G₊` in **every** family. This
excludes a lower crossing between zero and `L` by convexity. For the other
side, one admissible vector with negative geometric work suffices if

$$
  \frac{v^* K_+v}{-v^* G_+v}\le U .
$$

The first load minimizes that quotient on the compressive directions
by the [symmetric definite reduction](https://www.netlib.org/lapack/lug/node54.html)
applied to `−G₊` with metric `K₊`. Try the transferred candidate, then
reuse the shifted factors for a subspace correction. If either side
is inconclusive, solve the enlarged problem or report the missing bound.
Check scaled residuals and backward error. Store the shifts actually
tested. This bounds a load in one finite space only. Rebalancing can
move it in either direction. Replacing the linear pencil by a tangent
along a nonlinear path invalidates this argument. On the six-land
cylinder the [two larger spaces](EVIDENCE.md#can-two-wider-fields-catch-the-misses)
each caught all 30 missed loads. This check covers the linear angular
problem on a fixed meridian.

- [x] At a specified sizing load, screen directly by definiteness in the
  checked space. A negative-work direction establishes failure there.
  Compute the full crossing for close margins and finalists. Condense
  interior coordinates only with their inertia accounted for. A Ritz
  estimate without a lower bound cannot settle a close margin.
- [x] Match clusters on common physical samples using the smallest squared
  cosine of the principal angles between subspaces. Carry multiplicities
  and family labels. Include all modes whose uncertainty intervals overlap
  and search one separated mode beyond them. Enlarge again if the cluster
  reaches the end of the retained list. Count modes by inertia at a common
  shift in a clear gap above the cluster on both meshes. Include conjugate
  copies. Where the first family intervals overlap report the competing
  set. After breaking symmetry compare coupled full-circle subspaces and
  the displacement energy on each land.

**Exit.** Recover the outward Design 2 pair separated by 0.012 kip even
when the vectors exchange order. Find phase 3 on the inward Design 3
6 × 0.325 in strip. Retain the four nearly equal family loads on the
wide strip. Inject missed families, a failed bracket and a failed wider
preload. Each must block an unsupported critical factor.

### 4. Spend work where it changes a decision

Start the six-land trial with the measured order-36 space and test a
cheaper start. Reuse a previously accepted space on neighboring designs.
A smooth shell starts with harmonics alone. After a failed wider check, use
the newly found mode or unresolved reading to guide the next refinement.

- [ ] In `analysis/accuracy.py`, `enrichment.py` and `refine.py`, compare
  the next harmonic band, higher degree in the land or panel, changes
  in reach and a split along the meridian. Include the preload, every competing cluster, requested
  readings and moving peaks. Never assume that changing the land degree
  alone will reveal a missing panel mode. For a nominated reading, test the
  residual against its elastic adjoint on the enlarged space.
- [x] Screen groups with the elastic work left after retained coordinates
  readjust. With retained block `A`, coupling `B`, candidate block `D` and
  normalized residuals `r₀` and `r₁`, use the incremental work

$$
 S=D-B^*A^{-1}B,\qquad d=r_1-B^*A^{-1}r_0,\qquad
 \eta^2=d^*S^{-1}d .
$$

  Use solves with the retained positive elastic factor. Verify against a
  direct enlarged solve. Scale the preload by the square root of external
  work for the linear compression fixture and the modes to unit elastic
  energy. Flag a singular metric. This is a ranking heuristic. The
  [theory for adaptive elliptic equations](https://people.math.sc.edu/devore/publications/adaptivepde12.pdf)
  gives no error bound for this buckling search.

- [ ] Batch inexpensive screens. Recheck a shortlist with the full
  coupling, rank expected improvement in the worst outstanding reading
  per added millisecond, and mark several disjoint supports together.
  Calibrate cost from recorded timings per block size. Compare with
  exhaustive single-group trials on small meshes. Always reserve budget
  for an independent wider search so the ranking cannot veto a new mode.
- [ ] Refine along the meridian from the first cylinder milestone. Measure
  half-waves and bending work in the governing and competing modes.
  Compare element splits with local degree growth. Check each direction
  separately in qualification and whenever margins are close. A combined
  check can hide opposing angular and meridian changes.
- [ ] Transfer the state, restore equilibrium, rebuild the loaded tangent,
  relocate peaks and retest. Require two successive accepted comparisons
  for requested outputs and a separate enlargement in each relevant
  direction. Record tested sets, last changes, guard results, costs and
  next rejected or untested group. A budget stop leaves that reading open.
  The [moving peak comparison](EVIDENCE.md#where-is-the-largest-compression)
  now tests both fields at each competing station on two reporting
  grids. [Shorter elements at both ends](EVIDENCE.md#what-can-we-report-at-the-cut)
  settled the section averages on both nominal cylinders. Raising
  both degrees still changed the corner forces by more than 4%.

Give the analyst control through `Accuracy` and the requested probes.
Keep the existing meaning of a fixed mesh and fixed orders. Add separate
limits for polynomial degree, meridian splits, memory and total work. For an
automatic solve, save each accepted space, the comparison used to accept
it and the next proposed change. Replay must reproduce the result without
rerunning the choices. Test that a restart with tighter tolerances continues
the search and that a smaller budget returns explicit partial evidence.

**Exit.** Reproduce the gauge decision, all six uniform controls without
local polynomials and the 70-drawing tests below. On outward Design 2, width 8 in,
gauge 0.180 in and opposite offset, compare with **3,859.91 kip at 24**
meridian elements and **3,794.91 kip at 192**. At 256 the new comparison
gives **3,794.856 kip with split 12/36**. The [complete group](EVIDENCE.md#does-the-mesh-change-the-group)
kept all 12 modes across 192 and 256 elements. The [256-element force
check](results/reflection/wide.jsonl) gave −1,000.00000008 kip at
midspan and +1,000.00000000 kip at the start. A claim of angular convergence at 24 must retain the
65 kip lengthwise discrepancy.

### 5. Extend the verified linear bond to finite rotation

The nominal adaptive cylinder still has jumps of +119.17 lbf/in in hoop
force and −13.48 lbf in/in in hoop moment at midspan. Refining a smooth
basis can give an excellent load while keeping the wrong continuity at
the seam.

- [x] Recover the step 1 linear bond in the small-motion limit. Check
  independent in-plane stretch on each side. Use the one-sided edge
  derivatives for the jump.
- [x] For finite rotation, express the [common tangent plane](../../docs/theory/shell-energy.md#a-longitudinal-edge)
  in a frame along the physical edge. For the map `q = φ(x)` include
  both `Jᵀ K J` and `Σ rᵢ ∇²φᵢ` in the reduced tangent, with `J = ∂φ/∂x`.
  Check normals, projected area, virtual work and both directional
  variations. Stop if the local coordinates become singular.
  The [point test](EVIDENCE.md#can-the-two-sides-rotate-together)
  checks the local map. The [cylinder reference](EVIDENCE.md#can-the-plane-hold-along-the-full-bond)
  now assembles the finite correction between nodes and verifies
  the two variations, common normals and global end work. Keep the
  installed sharp trial linear pending local force and moment checks.
- [x] Verify tension, bending, twist, thermal mismatch and eccentric stock
  in the cylinder reference. The [59 local comparisons](EVIDENCE.md#do-the-two-sides-transmit-the-same-force)
  report both sides, offset work, the 200 mm averaging width and the
  locations of the largest force and moment discrepancies.
- [x] Balance a [load applied directly along the seam](EVIDENCE.md#what-jump-should-a-loaded-edge-carry).
  The final two 64-element trials balanced 5,000 N/m to 0.17 N/m.
  Keep individual readings open where the component checks still fail.
  In twist the radial readings differed by almost 5% at degree ten.
  [Raising degree](EVIDENCE.md#does-twist-need-a-longer-mesh-or-a-higher-degree)
  brought that below 1% but changed the sign of the jump more than
  once. Keep the small component open.

**Exit.** Recover the exact constant-force stepped-wall tests and compare
one-sided traces with a separately refined calculation. No seam reading can
inherit a pass from a buckling load. A singular endpoint gets a resultant
or a finite-width average, with the point value explicitly unresolved.

### 6. Follow the drawing along the meridian

- [x] Exercise a cylinder, both taper directions, sphere, ellipsoid,
  knuckle and a smooth user profile with varying curvature. Evaluate the
  derivatives in the actual parameter and convert to arc length. Preserve
  signed curvature, rigid translations and rotations. Use a physical ring
  or an explicit unsupported result at a corner. Reject a sharp apex until
  it has its own end condition. The [cubic profile](EVIDENCE.md#can-a-v2-meridian-carry-the-same-load-in-the-common-solver)
  now uses the same radius, derivatives and signed curvature on both paths.
- [x] At a smooth pole constrain the Cartesian limits before evaluating
  terms containing `1/r`. Test orders 0, 1 and 2 explicitly, including
  transverse translation and tilt. Start with a regular Fourier cap.
  Taper polynomial amplitudes and their slopes to zero at its boundary, then
  shrink the cap and test sensitivity. A fixed physical strip cannot run
  unchanged to zero radius. Require a defined termination. For the
  [polar comparison](EVIDENCE.md#does-a-smaller-polar-cap-change-the-answer)
  I stopped the stock at the quarter meridians and tested four cap
  sizes at fixed physical width. For the smoothness issue see [Toshniwal et al.](https://www.sciencedirect.com/science/article/pii/S004578251631533X).
- [x] For width `w` follow the true span `w/r(s)` at every quadrature
  station. First use fixed angular supports on short meridian spans.
  Benchmark moving supports for steep tapers. Differentiate center and
  width in the meridional, mixed, second and shape derivatives. Test by
  rotating and translating an edge through the integration points.
  The [six open profiles](EVIDENCE.md#should-the-polynomials-follow-a-taper)
  compare both fixed choices and moving supports in linear equilibrium.
  Keep the sharp curved bond and the pole separate.
- [x] Limit the local polynomials along the shell using nested meridian functions
  with compatible end value and slope. Compare with polynomials active along
  the whole part. Test a land runout, a short pad and a load applied far
  from the edge. A new artificial boundary must transmit the same work.
  The [60 nested trials](EVIDENCE.md#how-much-of-the-length-needs-local-polynomials)
  check work on both sides and against the field active everywhere.

**Exit.** Compare against analytic pressure and rigid-motion checks, a
refined full circle and independently varied meridian and angular meshes.
Vary thickness and element aspect ratio to expose artificial stiffness.
Keep [spacing warnings](../../docs/user-guide/resolution.md) visible even
where the numerical answer has settled.

### 7. Carry the field through a load path and a design sweep

- [ ] Run both signs of pressure, cap thrust, bending, torque, heat,
  a partly filled tank and a common dome. Check reaction balance and the
  work of the moving pressure surface and liquid level. Repeat eligible
  cases through shared nodes and explicit rings. Include a rigid coordinate
  that carries zero reaction. The [finite pressure tests](EVIDENCE.md#does-the-cap-carry-the-pressure-on-its-deformed-area)
  compare the actual skin and cap work against the pressure potential
  under both signs, with and without torque. The [rounded bond](EVIDENCE.md#do-the-same-polynomials-work-through-a-ring)
  passed the signed vessel, zero frame reaction, heated barrel and
  fixed-level common dome tests through rings. The liquid and common
  dome still need the same checks with the finite strip.
- [ ] Freeze the space during a Newton correction and a stability bracket.
  If the guard fails, transfer and re-equilibrate at both ends, recheck
  the signs and rebuild the bracket. Exercise a fold with arc length and a
  branch that loses symmetry. Retain the last accepted state and cause of
  failure. Keep a tested bound distinct from a bracketed instability.
  The [short doubler](EVIDENCE.md#where-does-the-cap-turn) now has
  separate fresh arc length brackets at larger orders, degree and
  mesh sizes. The −10 kPa control retains a tested bound alone.
- [ ] Differentiate the equilibrium and isolated modes with a frozen
  selection of supports. Include changing integration limits, basis and
  constraint derivatives. Check wall gauge, angle, width, radius, load and
  temperature against step-size sweeps. At a mode crossing, rank change or
  active-set change report the event and compare the competing branches.
  The short doubler now passes span and angle checks on both meridian
  assemblies after aligning the QR columns before taking differences.
- [ ] Group repeated cases by geometry, constraints and basis. Reuse
  symbolic structure, multiple right-hand sides and modal starts. Reuse
  a numeric factor only for an unchanged operator. Vary a single input at
  a time and compare with a fresh solve. Group similar designs in bounded
  chunks, then independently recheck finalists and close margins from
  cold starts. The [first compression sweep](EVIDENCE.md#can-the-same-drawing-carry-several-compression-cases)
  reproduced 16 fresh searches with 56 solves against 224. It covers
  proportional pairs on the same drawing. Across [20 timed pairs](results/fold/batch_time.jsonl)
  all 80 warm decisions agreed. Shared searches gave 3.99 times
  the throughput with slightly higher peak memory. Other loads
  need their own equilibrium checks.

**Exit.** Preserve the signs, reactions, order changes, rejected solves,
strength recovery and sizing decisions of the existing paths. A skipped
candidate must retain its reason. A design that depends on an unresolved
quantity cannot win a sizing search by default.

### 8. Route both study formats through the same analysis

- [x] Inventory the public Python calls, v1 and v2 examples, studies,
  files, inspection, extraction of restraint, restarts and unsupported
  cases. For each record input units, conventions, expected readings and
  owner test. Keep `prepare(wall)` and base imports independent of solver
  extras. Keep the typed drawing and history inputs in `study`.
- [ ] Translate intact v2 studies into the common analysis in this order.
  The [first comparisons](EVIDENCE.md#which-v2-cases-can-we-compare-directly)
  translate the packaged interstage at reference temperature, two
  pressure reversals, one offset spring and three angular inserts.
  No study changes its default route.

| Promotion | Comparison required before changing the default |
| --- | --- |
| Continuous shells and rings | Meridian and datum, signed areas, support reactions, pressure on each side, virtual cuts and resultants |
| Lands, named features and pads | Pickup, offsets, transferred moment, one-sided stresses and pad rotation through the angular origin |
| Heat and histories | Prescribed and conducted temperature, temperature-dependent section data and allowables, staged versus simultaneous filling, branch restart and exported reports |

- [ ] Keep thermal conduction as a source of fields for this shell
  calculation. Check heat balance and interpolation in physical
  coordinates. Prevent a second structural equilibrium loop in `study`.
  [Uniform cooling](EVIDENCE.md#does-a-temperature-field-give-the-same-thermal-load)
  passes the comparison for a cylinder with temperature-dependent
  properties. The field can be sampled across the seam and at each
  side of a joint. Nonuniform thermal loads and histories remain open.
- [ ] Run old and new calculations side by side in tests. Preserve
  `Accuracy`, fixed orders and `enrichment="off"` for replay. Version
  basis records and distinguish results resolved on the stated mesh from
  those with a separate meridian check. Preserve input schema, CLI,
  report units, feature names and saved histories. Switch one proven
  capability at a time. Roll back its routing if a required check fails.

**Exit.** All in-scope intact studies use the common path. Reject
unsupported geometry and joints at input without changing the
drawing. Keep thermal histories. Remove duplicate structural code
after its last in-scope caller has moved.


## How we will decide

These are **proposed engineering targets** for this work. They leave the
existing default tolerances alone. Freeze the cases, tolerances, hardware
and work limits before comparing candidates. Publish misses as well as
passes.

### Numerical tests

1. **Verify the reference.** For the 70 landed drawings use split 10/28,
   a higher degree, a wider Fourier calculation and increased quadrature.
   Match the geometry, datum, supports, preload, mode definition, interface
   continuity and meridian mesh. Where the prototype rounds an edge,
   also compare against a wider calculation with the same rounding.
   Report the change in bond model separately. Require the refined
   reference load to settle within 0.02% and the mode cluster to persist.
   If it fails, keep the row open and investigate with a graded full
   circle. Never drop it from the
   denominator. Use separate derivations or solvers for the physical
   checks.
2. **Pass the angular test.** Target 70/70 within 0.1% on a fixed mesh,
   with squared mode or subspace agreement at least 0.99 and the correct
   multiplicity. Require the right gauge decisions. Include −1,000 kip
   axial force, zero pressure, zero cap thrust and +1,000 kip reaction on
   the NASA fixture. Check resultant balance to 10⁻⁶ of the applied scale,
   independently of eigenvalue error.
3. **Pass the whole calculation.** Refine quadrature, meridian, angular
   space and path step separately, then together. Target 0.1% on first
   load and 0.5% on specified section averages, pickup and nominal member
   stresses against the refined results. Set absolute floors in physical
   units before running near-zero comparisons. Withhold each failed claim
   separately. Report force, motion, work, peak location and bracket width.
   The pre-existing smooth-shell tolerances still apply where tighter.
4. **Test unfamiliar drawings.** Before tuning the selector, reserve 30
   additional cases with a saved generator and seed. Use ten landed
   barrels, ten tapered or curved profiles and ten eccentric loads on
   continuous rings. Include a nearly uniform seam, a narrow strip, an offset reversal,
   a short runout and a family crossing. Freeze the candidate before
   exposing the answers. Require all supported cases to meet their
   declared targets. Track unresolved cases separately from wrong answers.
   Accept zero false passes, missed lower clusters or false stability
   claims. A failed case joins regression and needs a fresh blind replacement.
5. **Keep model disagreement visible.** The outward Design 1 prediction
   near 3,904 kip still differs from the 4,077 kip smeared STAGS result.
   Compare datum, ABD and offset, end restraints, prestress fields, then
   geometric work projected on the same shape, one change per run. Keep
   the 3,329 kip detailed drawing separate. No tuning to the published
   number. Report the open discrepancy wherever absolute capacity is used.
6. **Require a separate mechanics check.** Before the first cylinder
   release, compare the inward nominal and the wide strip with an
   independently derived spatial shell using the same explicit ABD,
   offsets, end work and load definition. Check the prestress field
   before the modes. Start outward Design 1 at the same time. Keep
   absolute outward capacity open until its discrepancy is understood.

### Time and memory

Measure the time to a **checked answer**. Use a fresh process for cold
start and at least 20 interleaved warm repetitions per finalist on the
same machine. Pin the thread count and record versions, precision,
compiler cache state, peak resident memory, unknowns per block,
factorizations, iterations, passes and unresolved count. Report median
and 95th percentile. Break out preparation, assembly, preload, search,
guard tests, recovery and export. Retain raw rows with the revision.

| Workload | Proposed target on the reference Mac |
| --- | --- |
| Smooth 32 and 160 element sweeps, also 160 with orders 0–80 | Retain at least 95% of same-host throughput for each and stay within 10% of peak memory at the same chunk size |
| `lands48`, fixed loaded state, stability search only | Warm median ≤0.50 s and peak ≤1 GB |
| Inward and outward nominal cylinder, 24 elements, one thread, fixed space | Warm median ≤0.20 s each for the prototype scope including preload, resultants and all families |
| Same nominal cases, automatic space and wider checks on that mesh | Warm median ≤0.50 s, 95th percentile ≤1 s including rejected passes, peak ≤1 GB |
| Gauge and width sweep with repeat cases | At least 2× as many checked answers per second as separate automatic calls, identical decisions after fresh replay |
| Wide land, taper, dome and continuous ring | First establish cold and warm time at matched accuracy. Aim to halve total time against the fastest verified existing path on each case |

The [compiled smooth baselines](../../benchmarks/numba_core.jsonl) were
12,813, 2,807 and 966 design/case pairs per second on ten threads. Rerun
them on the comparison host. Also time the fastest split degree that
passes on each cylinder, including 8/20 on all 24 later drawings. Give
both methods the same recovery and verification work. Plot time and peak
memory against error and report the slowest drawing. A cheaper fixed
calculation and a fully checked adaptive calculation belong in different
columns.

**Proposed rule for a speed win.** Before opening the blind drawings,
lock the starting degree, reach, refinement rules and this timing margin.
On an idle host require at least 10% less median time to the same checked
outputs, with a paired 95% confidence interval for the time ratio below
one. Report the full timing distribution. Choose the fastest passing
split baseline by the same procedure, including 6/14 where it passes.
Check the repeated pattern, one narrow land and six with one altered.
The [full-circle reference](circle.py) supplies the two asymmetric
comparisons with the same strip slopes as the sector calculation.

Require a measured advantage on at least one of those workloads before
promoting the method. Publish losses on the others. The single narrow
strip passed on the third trial. Keep split visible
in the benchmarks and leave defaults unchanged. The half-second target
above applies only to the specified mesh. Measure time to a meridian-checked answer
separately.

The stretch goal is to beat the fastest passing split calculation over
the full 70-drawing sweep. Measure the gain from each change by switching
on cyclic assembly, compact support, batched marking, meridian refinement
and reuse in turn. Record which step saved time and which caught a wrong
answer.

If automatic selection misses its budget, profile how much time went to
discarded candidates. First try reuse and batched screening, then local
meridian support. Keep the current default for that workload until it
passes. Never buy speed by shrinking a guard search, relaxing balance or
omitting a failed drawing.

## First working session

On the combined checkout, establish the baseline before changing the
angular evaluator. The last two checks require the compiled solver from
step 0.

```bash
uv run --locked --extra solver python -m benchmarks.wavelet.review
uv run --locked --extra solver python -m benchmarks.wavelet.peer sweep
uv run --locked --extra solver pytest -q tests/test_wavelet_lands.py tests/test_land_gauges.py tests/test_shell_equivalence.py tests/test_shell_architecture.py
uv run --locked --extra solver pytest -q tests/test_cyclic.py tests/test_prestress.py tests/test_land_equilibrium.py
uv run --locked --extra solver pytest -q tests/test_lowest.py
uv run --locked --extra solver --group reference python tests/reference_taper.py
```

The first command reads the archive. It does not time the working tree.
Use the [reproduction commands](../../docs/validation/wavelet-lands.md#reproduce-the-comparison)
for new rows and `uv run --locked --extra solver python benchmarks/numba_core.py`
for the compiled cases. Preserve unresolved rows and separate archived
measurements from new ones.

At each promotion run the full tests, import and architecture checks,
lint, format, type checking, strict handbook build and link checks. Archive
a before-and-after scorecard and one replayable failing case for each
rejected shortcut. Keep wall packaging and releases separate. Once the
intact shell passes, the same kinematic map is the place to add sectioned
rings, consistent mass and signed imperfections. Each needs independent
mechanics tests before it enters the design loop.
