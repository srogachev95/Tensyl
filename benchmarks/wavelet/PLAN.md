# One Fourier–wavelet formulation for Tensyl

**Execution plan · 25 December 2026 · wavelet study `77974cd` · compiled solver `33e3db0`**

A designer should be able to add a weld land to a cylinder, put a dome on it,
attach a skirt over part of a ring and run the same study. The drawing, loads
and requested accuracy should determine where Tensyl spends the time. The
designer should never have to choose a shell element to make that happen.

**Keep the meridian elements and use Fourier harmonics around the
shell.** Give the same displacement field compact Hermite wavelets wherever
the global waves are expensive to resolve. Keep the physical edges of the
drawing exact in the integrals. Derive equilibrium, stability, recovery and
sensitivities from that field and the same shell energy.

The first deliverable is a compression test on a cylinder with six weld lands,
from a prepared drawing through a checked first load and section readings.
The last is one analysis path for intact shells of revolution in both study
formats. Cutouts are deferred. Preserve their existing experimental behavior
during the migration. A cutout changes the domain and deserves its own
decision before the old angular mesh can be removed.

The two revisions above are separate descendants of `ea3e16f`. The new
cyclic solver has passed the four-element taper check. The wavelets
still run in `benchmarks/wavelet`.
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
| Existing edges, order 36 and one wavelet pair per edge | 0.048% | 3.513% | 174 ms |
| Adaptive from enriched 24 | 0.038% | 0.352% | 1,546 ms |
| Split degrees 6/14 | 0.00227% | 0.234% | 130 ms |

Adaptive used four additions on the first set and in the timing, three on
the second set. All 46 four-addition runs exhausted the pass budget with
work left. The 24 cases are now known. Use all 70 for development.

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
 +\sum_{j\in A}c_j(s)\psi_j(\theta).
$$

* The harmonics carry rigid motion, long waves and overall buckling.
  The edge functions `B` represent the known changes of section. Start
  with the present functions for a controlled comparison.
* Each compact detail adds the missing midpoint value and scaled slope
  relative to a cubic through the endpoints. Its value and slope vanish
  at both ends. Bisect the land, the panel or an interval crossing the
  edge. See [Ranirina and de Villiers](https://doi.org/10.1016/j.cam.2018.08.007)
  and the [prototype](../../benchmarks/wavelet/space.py).
* An empty detail set must incur no wavelet allocation or quadrature cost.
  A smooth axisymmetric equilibrium can use order zero. Its stability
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

Complete 0–4 for the first usable cylinder. Start 5 and 6 once the common
field in 1 is available. Both must pass before extending the adaptive solve
to nonlinear paths in 7. Start the study inventory immediately. Switch
callers in 8 only as each capability passes. Each checkbox is intended to
land with its tests and the corresponding handbook change.

### 0. Bring the cylinder study and the verified taper together

Start the integration from the compiled solver containing `33e3db0`
and the bandwidth and near-zero shift corrections in `d93cbe7`.
Bring over the wavelet study, tests and documentation. Preserve newer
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
  introducing wavelets into the library. It precedes `d93cbe7`.
- [ ] On the combined revision run `tests/test_prestress.py`,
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
with wavelets in step 1 using a dense reference with those same columns.
Do not require 27.23504 after changing the trial space.

### 1. Give the solver one angular field

- [ ] Extend `system/angular.py` with a detail hierarchy and a single
  evaluator for values, first and second derivatives, one-sided limits,
  quadrature, loads, transfer and replay. Store edge owner, support, level,
  midpoint, scale, phase and parent. Handle wrapping through zero, unequal
  spacing and coincident owners. Group copies only when symmetry permits.
- [ ] Split integration at every material edge and polynomial break.
  Preserve the [physical land integral](../../docs/user-guide/lands.md#integrate-the-physical-boundary).
  Check smooth and piecewise products with an independently refined rule.
  Subtract the Fourier projection before normalizing details, then use
  weighted rank-revealing QR. Preserve the Fourier columns exactly. Report
  lost rank and its physical effect. Never silently discard a requested mode.
- [ ] Keep compact functions in physical coordinates for integration. Apply
  the change of basis and its adjoint to coefficients and forces at the
  boundaries of the operator. Test virtual work, nested transfer, rotated
  copies and replay even when the column ordering changes.

**Exit.** Reproduce any cubic with zero midpoint detail, preserve rigid
motions and recover the old fits with details off. Repeat the failed
order-96 conditioning cases, then orders 144 and 192 with extra quadrature.
Match the prototype on both nominal cylinders with the *same* columns and
constraints before changing the refinement policy.

### 2. Move the speedup into the common assembly

The nominal inward enriched-48 calculation took 4.62 s on `ea3e16f` and
0.172 s in the special cylinder code. Both used zero wavelets. Retime the
compiled solver at the same scope. Extend `system/families.py` and
`solve/lowest.py` from `33e3db0`. They already assemble and bound cyclic
families for the existing basis.

- [ ] In `element/kernel.py` and `system`, precompute the meridian factors
  and angular moments that are constant over an element or repeated section.
  Assemble only overlapping compact supports and the required global-to-local
  blocks. Compare every specialization with direct integration using the
  same strains, section, pressure face, end work and constraints.
- [ ] Use the smallest sector that preserves the **whole loaded problem**.
  Use independent orders for a rotationally invariant tangent. For `m`
  identical repeats, couple signed orders with the same residue modulo `m`.
  Six lands require families 0, 1, 2 and 3 plus conjugacy for 5 and 4
  for real data. Keep both reflection parities. Without reflection, retain
  complex phases or equivalent paired real blocks. A single asymmetric pad
  or a symmetry-breaking equilibrium can require the full coupled circle.
- [ ] Factor small meridian bands directly. For large coupled cases reuse
  the same tangent products with a preconditioner built from the smooth
  harmonic blocks and overlapping detail blocks. Measure the crossover in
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
- [ ] Match clusters on common physical samples using the smallest squared
  cosine of the principal angles between subspaces. Carry multiplicities
  and family labels. Include all modes whose uncertainty intervals overlap
  and search one separated mode beyond them. Enlarge again if the cluster
  reaches the end of the retained list.

**Exit.** Recover the outward Design 2 pair separated by 0.012 kip even
when the vectors exchange order. Find phase 3 on the inward Design 3
6 × 0.325 in strip. Retain the four nearly equal family loads on the
wide strip. Inject missed families, a failed bracket and a failed wider
preload. Each must block an unsupported critical factor.

### 4. Spend work where it changes a decision

Start the six-land trial with enriched 36 and one pair per edge. Test a
cheaper start and reuse a previously accepted space on neighboring designs. Keep
the choice internal. A smooth shell starts with no details.

- [ ] In `analysis/accuracy.py`, `enrichment.py` and `refine.py`, compare
  the next harmonic band, land, panel and crossing details, and a split
  in the meridian. Include the preload, every competing cluster, requested
  readings and moving peaks. For a nominated reading, also test the
  residual against its elastic adjoint on the enlarged space.
- [ ] Screen groups with the elastic work left after retained coordinates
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
- [ ] Transfer the state, restore equilibrium, rebuild the loaded tangent,
  relocate peaks and retest. Require two successive accepted comparisons
  for requested outputs and a separate enlargement in each relevant
  direction. Record tested sets, last changes, guard results, costs and
  next rejected or untested group. A budget stop leaves that reading open.

Give the analyst control through `Accuracy` and the requested probes.
Keep the existing meaning of a fixed mesh and fixed orders. Add separate
limits for detail depth, meridian splits, memory and total work. For an
automatic solve, save each accepted space, the comparison used to accept
it and the next proposed change. Replay must reproduce the result without
rerunning the choices. Test that a restart with tighter tolerances continues
the search and that a smaller budget returns explicit partial evidence.

**Exit.** Reproduce the gauge decision, all six uniform controls without
details and the 70-drawing tests below. On outward Design 2, width 8 in,
gauge 0.180 in and opposite offset, compare with **3,859.91 kip at 24**
meridian elements and **3,794.91 kip at 192**. Extend beyond 192 to check
the reference. A claim of angular convergence at 24 must retain the
65 kip lengthwise discrepancy.


### 5. Resolve the mechanics at a bond

The nominal adaptive cylinder still has jumps of +119.17 lbf/in in hoop
force and −13.48 lbf in/in in hoop moment at midspan. Refining a smooth
basis can give an excellent load while keeping the wrong continuity at
the seam.

- [ ] Start with a straight edge in linear kinematics. Share physical
  position and normal rotation. Allow independent in-plane derivatives
  across the bond. Give the edge its own one-sided functions. Ordinary
  continuously differentiable wavelets cannot supply a derivative jump.
  Compare with the sharp linear and split calculations.
- [ ] For finite rotation, express the [common tangent plane](../../docs/theory/shell-energy.md#tangent-plane-at-a-change-of-section)
  in a frame along the physical edge. For the map `q = φ(x)` include
  both `Jᵀ K J` and `Σ rᵢ ∇²φᵢ` in the reduced tangent, with `J = ∂φ/∂x`.
  Check normals, projected area, virtual work and both directional
  variations. Stop if the local coordinates become singular.
- [ ] Verify tension, bending, twist, thermal mismatch and eccentric stock.
  Balance transmitted force and moment about the same datum, including
  offset work and line loads. Report the two sides, a specified physical
  averaging width and the location of the worst discrepancy.

**Exit.** Recover the exact constant-force stepped-wall tests and compare
one-sided traces with a separately refined calculation. No seam reading can
inherit a pass from a buckling load. A singular endpoint gets a resultant
or a finite-width average, with the point value explicitly unresolved.

### 6. Follow the drawing along the meridian

- [ ] Exercise a cylinder, both taper directions, sphere, ellipsoid,
  knuckle and a smooth user profile with varying curvature. Evaluate the
  derivatives in the actual parameter and convert to arc length. Preserve
  signed curvature, rigid translations and rotations. Use a physical ring
  or an explicit unsupported result at a corner. Reject a sharp apex until
  it has its own end condition.
- [ ] At a smooth pole constrain the Cartesian limits before evaluating
  terms containing `1/r`. Test orders 0, 1 and 2 explicitly, including
  transverse translation and tilt. Start with a regular Fourier cap.
  Taper detail amplitudes and their slopes to zero at its boundary, then
  shrink the cap and test sensitivity. A fixed physical strip cannot run
  unchanged to zero radius. Require a defined termination. For the
  smoothness issue see [Toshniwal et al.](https://www.sciencedirect.com/science/article/pii/S004578251631533X).
- [ ] For width `w` follow the true span `w/r(s)` at every quadrature
  station. First use fixed angular supports on short meridian spans.
  Benchmark moving supports for steep tapers. Differentiate center and
  width in the meridional, mixed, second and shape derivatives. Test by
  rotating and translating an edge through the integration points.
- [ ] Localize detail along the shell using nested meridian functions
  with compatible end value and slope. Compare with details active along
  the whole part. Test a land runout, a short pad and a load applied far
  from the edge. A new artificial boundary must transmit the same work.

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
  that carries zero reaction.
- [ ] Freeze the space during a Newton correction and a stability bracket.
  If the guard fails, transfer and re-equilibrate at both ends, recheck
  the signs and rebuild the bracket. Exercise a fold with arc length and a
  branch that loses symmetry. Retain the last accepted state and cause of
  failure. Keep a tested bound distinct from a bracketed instability.
- [ ] Differentiate the equilibrium and isolated modes with a frozen
  selection of supports. Include changing integration limits, basis and
  constraint derivatives. Check wall gauge, angle, width, radius, load and
  temperature against step-size sweeps. At a mode crossing, rank change or
  active-set change report the event and compare the competing branches.
- [ ] Group repeated cases by geometry, constraints and basis. Reuse
  symbolic structure, multiple right-hand sides and modal starts. Reuse
  a numeric factor only for an unchanged operator. Vary a single input at
  a time and compare with a fresh solve. Group similar designs in bounded
  chunks, then independently recheck finalists and close margins from
  cold starts.

**Exit.** Preserve the signs, reactions, order changes, rejected solves,
strength recovery and sizing decisions of the existing paths. A skipped
candidate must retain its reason. A design that depends on an unresolved
quantity cannot win a sizing search by default.

### 8. Route both study formats through the same analysis

- [ ] Inventory the public Python calls, v1 and v2 examples, studies,
  files, inspection, extraction of restraint, restarts and unsupported
  cases. For each record input units, conventions, expected readings and
  owner test. Keep `prepare(wall)` and base imports independent of solver
  extras. Keep the typed drawing and history inputs in `study`.
- [ ] Translate intact v2 studies into the common analysis in this order.

| Promotion | Comparison required before changing the default |
| --- | --- |
| Continuous shells and rings | Meridian and datum, signed areas, support reactions, pressure on each side, virtual cuts and resultants |
| Lands, named features and pads | Pickup, offsets, transferred moment, one-sided stresses and pad rotation through the angular origin |
| Interrupted bonds | Tied, elastic and free arcs, gap opening at both ends, integrated actions and first two mode subspaces on the [interstage](../../docs/user-guide/drawings.md) and taper |
| Heat and histories | Prescribed and conducted temperature, temperature-dependent section data and allowables, staged versus simultaneous filling, branch restart and exported reports |

- [ ] For partial ties give each side a ring trace. Add compact relative
  motion on released arcs. Enforce compatibility on tied arcs and include
  spring work on elastic arcs. A single finite Fourier difference forced
  to vanish over a tied interval can lock the entire free arc. Verify an
  unloaded opening and an endpoint shifted off the sampling grid against
  [graded independent models](../../docs/validation/stage.md).
- [ ] Keep thermal conduction as a source of fields for this shell
  calculation. Check heat balance and interpolation in physical
  coordinates. Prevent a second structural equilibrium loop in `study`.
- [ ] Run old and new calculations side by side in tests. Preserve
  `Accuracy`, fixed orders and `enrichment="off"` for replay. Version
  basis records and distinguish results resolved on the stated mesh from
  those with a separate meridian check. Preserve input schema, CLI,
  report units, feature names and saved histories. Switch one proven
  capability at a time. Roll back its routing if a required check fails.

**Exit.** All intact studies use the common path. Keep an explicit
compatibility path for existing cutout drawings until their scope is
decided. Never fill a hole, tie a released edge or discard a thermal
history to make a drawing fit. Remove duplicate structural code only
after its final supported caller has moved.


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
   If it fails, keep the row open
   and investigate with a graded full circle. Never drop it from the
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
   barrels, ten tapered or curved profiles and ten asymmetric joints or
   loads. Include a nearly uniform seam, a narrow strip, an offset reversal,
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
| Wide land, taper, dome and interrupted joint | First establish cold and warm time at matched accuracy. Aim to halve total time against the fastest verified existing path on each case |

The [compiled smooth baselines](../../benchmarks/numba_core.jsonl) were
12,813, 2,807 and 966 design/case pairs per second on ten threads. Rerun
them on the comparison host. Also time the fastest split degree that
passes on each cylinder, including 8/20 on all 24 later drawings. Give
both methods the same recovery and verification work. Plot time and peak
memory against error and report the slowest drawing. A cheaper fixed
calculation and a fully checked adaptive calculation belong in different
columns.

The stretch goal is to beat the fastest passing split calculation over
the full 70-drawing sweep. Compare total elapsed time at equal accuracy
and coverage. Measure the gain from each change separately by switching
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
