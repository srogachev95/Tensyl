# What does an adaptive shell calculation cost?

On a welded barrel, a small change in the buckling load can hide a change
in which panels move together. Time the calculation through the last
shape check. Include discarded meshes, rejected steps and stress recovery.

The [three drawings](hp.md#what-was-built) use the same sections, pressure
signs, end restraints and ascent loads in both calculations. The distinction
is the space of admissible angular displacements. Both use the same shell
energy, meridian interpolation, continuation and stability search.
The comparator includes [Fourier waves, edge functions and local
polynomials](wavelet-lands.md). On the stage the angular field reduces to
a constant in both calculations.

## Compare the calculations

| Calculation | hp | Enriched Fourier | Load gap | Squared overlap | hp time | Fourier time |
|---|---:|---:|---:|---:|---:|---:|
| Barrel, bifurcation | −2,354.89 kip | −2,353.87 kip | 0.0436% | 1.000000 | 267.60 s | 286.81 s |
| Head, limit point | −2.78487 MPa | −2.78428 MPa | 0.0212% | 1.000000 | 130.26 s | 514.65 s |
| Barrel, linear | −2,502.750 kip | −2,502.748 kip | 0.000047% | 1.000000 | 0.78 s | 1.37 s |
| Head, linear | −4.65507 MPa | −4.65418 MPa | 0.0191% | 0.999995 | 1.26 s | 5.15 s |

The load gap is the absolute difference divided by the hp magnitude.
The linear calculations each took four trials. The barrel selected
phase three out of six. The head selected phase two out of ten.
The final linear hp solves took 0.41 and 0.65 s, about half the total
cost in each case.

The nonlinear barrel illustrates the cost of selecting the field. The
first two single-panel hp spaces at 96 elements gave 2,361.03 and
2,357.95 kip in phase zero. Placing short intervals beside the bonds
gave 2,355.43 kip in **phase three**. An increase in degree and a smaller
path step confirmed that choice. Nine hp trials used 267.60 s, including
87.28 s for the accepted solve. Enriched Fourier took five trials and
286.81 s, including 108.28 s for the accepted solve. Its initial trial
also returned phase zero. The two complete times are close enough that
I would give neither approach a decisive speed advantage on this barrel.

The head reached its pressure maximum in phase zero in both calculations.
Each used five trials. The linear estimate on the original geometry is
about 67% higher in magnitude than the limit pressure. That difference
is much larger than the effect of changing the angular basis.

**Common-dome stage.** Both constant-field calculations needed five
meshes, from 60 through 960 elements, and took 0.37 s each. Keeping six
coordinates took 7.60 s. The 12 signed extrema and axial support
reaction agreed within a relative tolerance of \(10^{-7}\) at every
level. The last mesh change was 0.474%. Peak skin von Mises stress was
15.55 MPa on the aft head and 12.40 MPa on the common head. The
mid-parameter pressure differential on the common head was −6.727 kPa
and the skirt support reaction was +90.21 kN.

The calculations ran serially on an Apple M5 Pro with four Numba threads.
These are elapsed times from drawing construction through mode sampling
or strength recovery, including the comparisons that selected the result.
They exclude imports, cache warm-up and display. The short linear checks
and constant-field stage costs are medians of three complete searches.
The two nonlinear searches per drawing and the six-column stage check
are single measurements. Treat small timing differences as inconclusive.

## What was timed

Start with a 24-element trial. Compare the next angular space at 48 and
96 meridian elements. At 96, increase the angular resolution again.
A change of event, sector phase, more than 1% loss of squared shape
overlap or a relative load change of 0.1% or more prevents acceptance.
If the comparison fails, advance one angular space, recheck the meridian
and reuse any completed trial. Return the richer solution. For a
nonlinear calculation also halve the initial path step from 0.30 to 0.15
on that space and require agreement. The relative tolerance on the
bracket in arc length is 0.0001. Exhausting the finite list leaves the
answer unresolved.

- The hp search starts with a single stock arc and a single clear panel,
  at degrees (4, 6), (6, 10) and (8, 14). Next split the clear panel at
  2.5% and 97.5% of its width. Use stock degree 8 and panel degrees
  (5, 12, 5), then stock degree 10 and panel degrees (6, 14, 6).
  Resolve the angular integral on each arc using its own degree.
- Enriched Fourier starts at twice the land count and adds twice the
  count at each step. The equilibrium uses multiples of the count and the
  perturbation uses every order through the cutoff. Stock degree is six.
  Adjacent panel patches use degree seven and extend one eighth of the
  clear width, capped at \(\pi/24\) radians. These local degrees and
  supports stay fixed as the Fourier cutoff grows.

For the overlap, sample all three translations at common meridian nodes
and 64 azimuths per sector. Normalize the squared projection of one mode
onto the other by its squared norm. For paired phases the target space
includes the rotated partner. A change of phase gives zero overlap. A
tight cluster of several unrelated modes in the same phase would need
a comparison of their whole subspaces.

The lists use experience from these drawings. They provide a common
automatic stopping rule for comparing costs. They cannot certify
convergence outside the tested spaces. The earlier [hp study](hp.md)
uses a different, longer angular search. Direct eigenvalue bounds refer
only to the retained coordinates. Physical uncertainty in a manufactured
shell can be much larger.

## Where the work went

**Axisymmetric response.** With no angular variation in the drawing,
supports or actions, keep the constant coordinate. This also works for
a wet, branched stage. Check the stress extrema for each part after every
meridian doubling and repeat recovery at thirteen samples per element
after the seven-sample results settle within 0.5%. Solve again with six
polynomial coordinates to check the reduction. The constant solution
only describes the symmetric equilibrium. It cannot exclude a lobe
forming under that load.

**Linear stability.** On a fixed partition, the unloaded section is
constant around each angular interval. Integrate its meridian stiffness
once, then weight it by products of angular values and derivatives.
The same separation applies to the uniform reference stiffness used to
scale the eigenproblem. Moving land boundaries retain the station rules.

For a mirrored shell and load, verify the computed preload and split the
perturbations by reflection. Both parities matter for the periodic and
alternating phases. In each conjugate pair a sector rotation supplies the
partner, so [one parity suffices](wavelet-lands.md#when-a-reflection-supplies-the-other-real-mode).
The regression compares the result with
the unreduced search. Both bases use this optimization.

Only the **linear barrel** permits an independent in-plane slope on each
side of a bond. Radial displacement and slope stay continuous. Sharing
all slopes in the [original study](hp.md) changed this estimate. On a
curved head and in both nonlinear calculations the prototype still shares
slopes. Enriched Fourier also carries short smooth transition functions
at the edges. Increasing polynomial degree on a wide interval can be
expensive when the transition is narrow.

## Smooth tube

No downcomer drawing was supplied. Use an illustrative smooth cylinder
of 12 in mean diameter, 0.060 in gauge and 100 in length. Repeat the
linear check at 12 in length to drive up the circumferential wave count.
Use the barrel material, clamp both cuts and apply −100 kPa per load
factor with virtual caps. There is no edge to enrich. This is the
smooth Fourier control.

Compute the linear mean preload, embed it in a polynomial sector and
recheck its residual. Use eight equal sectors and retain all five
independent phases. Compare with Fourier cutoffs 8, 16 and 24 at 24,
48, 96 and 144 elements. An angular Fourier transform of the sampled
displacement counts lobes after the solve. The phase alone cannot do
this. Orders one and seven lie in the same real phase on eight sectors.

| Length | hp degree | Lobes | Linear pressure | Gap from Fourier |
|---|---:|---:|---:|---:|
| 100 in | 4 | 3 | −66.249 kPa | 2.79% |
| 100 in | 8 | 3 | −64.448 kPa | <0.000001% |
| 12 in | 4 | 6 | −638.588 kPa | 26.51% |
| 12 in | 8 | 7 | −504.757 kPa | 0.00053% |
| 12 in | 12 | 7 | −504.755 kPa | <0.000001% |

These comparisons use the same 144 meridian elements. For the long tube
the change from 96 to 144 elements was 0.00287%, larger than the final
angular difference. At that last mesh, Fourier through order 24 took
0.081 s on each tube. A single hp solve took 0.125 s at degree eight on
the long tube and 0.229 s at degree twelve on the short one.

For the long tube, also trace the nonlinear branch with 48 and 96
elements and initial steps 0.20 and 0.10 respectively. At 96 elements
both found the three-lobe bifurcation at −64.4503 kPa within a path
bracket tolerance of \(2\times10^{-6}\). Degree eight took 2.58 s.
Fourier through order 24 took 0.084 s. These are individual path timings.
The nonlinear hp check retains polynomial coordinates during equilibrium
as well as stability. Fourier can keep the mean equilibrium and separate
the stability waves on this smooth drawing.

## What a replacement would have to preserve

I would keep one implementation of the energy, loads, constraints and
stability search. The polynomial partition is a candidate for the
angular field on welded shells. The tests still leave important gaps.

- A finite polynomial cannot represent a nonconstant sinusoid exactly.
  Fourier separates the waves of an ideal tube and encodes rigid
  translations and pole regularity analytically. A smooth tube with
  clamped ends does not test a free end, bending load or closed pole.
  The polynomial chain currently requires two open cuts.
- The weld cases use one repeated full-length pattern with a fixed angle
  on each section. A moving edge, pad, unequal welds or general ring load
  can require more coordinates, different constraints or the full circle.
  The explicit stage exercises the symmetric response only.
- The polynomial trial functions have local support before
  orthogonalization. The current matrix still couples the angular
  coordinates within each meridian block. Wider blocks consume memory
  rapidly. The [earlier 192-element trial](hp.md) exceeded the direct
  band budget. If the solver cannot bound a linear search, this benchmark
  records an unresolved result.
- Before retiring Fourier, compare reactions, signed stresses on both
  sides of a weld, nonlinear histories, gradients and sizing decisions.
  Matching a first eigenvalue or a nominal peak stress cannot settle
  any of those checks by itself.

## Can a scan set the reference surface?

The basis can carry the scan. A measured imperfection belongs in the
unloaded geometry. For a registered normal offset \(d(u,\theta)\) in
metres, measured along the chosen nominal unit normal, the proposed
surface is

\[
  \mathbf X_0(u,\theta) =
  \mathbf X_{\rm nominal}(u,\theta) +
  d(u,\theta)\,\mathbf n_{\rm nominal}(u,\theta).
\]

The prototype in `benchmarks/hp/imperfections.py` fits the signed offsets
on complete rings by weighted least squares and interpolates the
coefficients with a cubic spline in part fraction. Supply increasing
stations covering 0 to 1, a common array of azimuths in radians without
a repeated endpoint, and a station by angle array of offsets. Keep the
mean. Registration, datum selection and any smoothing of noisy scans
are upstream decisions. A discontinuity in stock gauge relative to the
drawing must not be counted again as a dent.

The synthetic exercise combines 0.4 mm ovality with one 1.2 mm inward
depression on a single weld. Fit 41 rings with 1,440 samples each, then
test between both stations and angles. Increasing the full-circle basis
from 48 to 120 to 180 columns reduced the maximum offset error from
0.103 to 0.00616 to 0.000103 mm. The finest fit recovered a depth of
1.200002 mm and introduced less than 0.000001 mm at any of the other
five weld centers. This is a noiseless interpolation check. Curvature
errors and measurement uncertainty need their own checks.

**The runs above all use nominal geometry.** To use the map in a
buckling prediction, form the unloaded metric, curvature, area weights,
pressure potential and boundary data consistently on the measured surface.
Check negligible strain and force at zero load, then verify the tangent
and compare against an independent imperfect-shell calculation. Starting
the perfect model with a displaced Newton iterate cannot accomplish this.
A defect on one weld also breaks the rotation symmetry. Budget for all
sectors to interact.

[NASA's full-scale cylinder study](https://ntrs.nasa.gov/citations/20180006174)
mapped measured imperfections into the model and also found sensitivity
to manufacturing residual stress and local skin buckling. Neither effect
is recovered by a better geometric fit. The example orthogrid is smeared
and its pitches are appreciable relative to the predicted half waves.
Use the [NASA shell stability guidance](https://ntrs.nasa.gov/citations/20205011530)
when assessing the relevance of ideal cylinder predictions.

## Reproduce the comparison

Run from a checkout with the solver extra. Keep the cases serial. The
output directory holds the trial histories, sampled mode arrays, scan
errors and a self-contained inspector. The inspector stores a low-rank
factorization of the sampled mode and checks its reconstruction before
export. The arbitrary sign is aligned within the welded comparisons.
The orientation of a smooth tube mode is arbitrary. Open `results.html`
and select **Explore 3D results** to compare the fields.

```bash
export NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 POLARS_MAX_THREADS=4
out=target/hp/optimized
uv run --extra solver python -m benchmarks.hp.race "$out" \
    barrel-path-enriched dome-path-enriched \
    barrel-linear-hp barrel-linear-enriched dome-linear-hp dome-linear-enriched \
    barrel-path-hp dome-path-hp
uv run --extra solver python -m benchmarks.hp.controls "$out"
uv run --extra solver python -m benchmarks.hp.controls "$out" compare
uv run --extra solver python -m benchmarks.hp.imperfections "$out"
uv run --extra solver python -m benchmarks.hp.report "$out"
```
