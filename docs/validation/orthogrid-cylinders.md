# Where a uniform orthogrid agrees with STAGS

Moving the ribs through the skin changes the sign of membrane–bending
coupling. It barely affects axial stiffness. Can a smeared Fourier wall
still reproduce the large change in buckling load? Use the **uniform**
cylinders in [Thornburgh and Hilburger, NASA/TM-2010-216876 (2010), section 2,
Table 2.1 and section 6, Table 6.2](https://ntrs.nasa.gov/citations/20110004012).
The report gives linear STAGS predictions for both rib placements and
also studies detailed features that the uniform model cannot see.

Run `uv run --extra solver python benchmarks/orthogrid_cylinders.py` from
the checkout. The regression tests use the same script. It reproduces the
source units of inches, lbf and psi, with compression magnitudes in kip.

## Hold the skin outer radius fixed

The skin outer radius is 108 in, the length 162 in, E = 11 million psi and
ν = 0.33. Set the reference radius to 108 − t/2 for **both** placements.
Height includes skin. Stringer and ring web thicknesses equal t for this
set. In the order (t, H, ring pitch, stringer pitch) the drawings are
(0.10, 1.30, 7, 3), (0.14, 1.50, 7, 4) and (0.06, 0.70, 9, 3).
Clamp the first cut and hold the other against rotation, radial motion
and spin while allowing a uniform shortening. At zero pressure
`caps=True` keeps the loaded end planar without adding thrust.
Search orders zero through 60 on a 90-element meridian.

For Design 1 the axial stiffness \(A_{11}\) is 1.67443 million lbf/in
and \(D_{11}-B_{11}^2/A_{11}\) is 190,879 lbf in. Both agree with the
rounded values in section 2 of the report. Reflection changes the sign of B,
including the axial bending induced by end compression.

## Separate two stability calculations

The benchmark constructs a fixed-reference pencil by order as a check on
[the coupled implementation](../user-guide/stability.md#compare-with-a-linear-buckling-prediction). Compute the
linear pre-stress \(S_1=(N_1,M_1)\) for one load increment and hold the
strain variations at the reference geometry. With \(\eta\) denoting the
six [shell measures](../theory/shell-energy.md), the trial work is

\[
v^T(K_0+\lambda G)v
=\int \delta\eta_0^T C\,\delta\eta_0
 + \lambda S_1^T\delta^2\eta_0 \; dA .
\]

No pressure, interfaces or changing supports enter this pencil. It shares
the element energy derivatives with the solver. The external evidence is
the published STAGS prediction. The **updated** column uses ordinary
`model.buckling`, resolving nonlinear equilibrium and forming its tangent
at each load. This difference matters even for elastic material.

| Design | Ribs | Published linear | Fixed reference | Updated | Updated order |
|---|---|---:|---:|---:|---:|
| 1 | Inward | 3034 | 3024.7 | 3024.5 | 10 |
| 1 | Outward | 4429 | 4418.6 | 4269.7 | 10 |
| 2 | Inward | 4898 | 4886.0 | 4921.5 | 10 |
| 2 | Outward | 7079 | 7062.8 | 6806.9 | 10 |
| 3 | Inward | 698 | 690.7 | 691.8 | 16 |
| 3 | Outward | 932 | 921.9 | 908.9 | 16 |

The largest fixed-reference difference is 1.1%. The updated predictions
differ by up to 0.9% for inward ribs and 3.9% for outward ribs. Doubling
the meridional count to 180 preserves all six updated orders and the
displayed loads. Agreement with these computed examples establishes no
test correlation or knockdown.

### A change in mode can cost very little load

Figure 2.2a of the report shows four axial half waves at order ten for
inward Design 1. A separate dense generalized eigensolve of the reference
pencil at order ten gives four lobes at 3024.695 kip and three at
3027.770 kip. The updated tangent selects three at onset. Lobe counts
here use the dominant radial phase after excluding values smaller than
0.1% of peak. Keep the close pair when evaluating sensitivities.

### End restraint and local details

For Design 1 the updated loads drop to 2919.3 and 3729.8 kip when the two
end rotations are released. With rotations held, replacing 2 in at each
end with flush 0.325 in solid bands gives 3012.6 and 4144.1 kip. This
controlled change isolates the end bands. Section 5 of the report also
includes six longitudinal lands and explicitly positioned stiffeners.
Its detailed inward result is 2487 kip. Treating the end-band-only result
as a prediction for that different drawing would be unconservative.

[Pitch checks](../user-guide/resolution.md) flag all six uniform modes.
In Design 3 the meridional pitch reaches about 30% of the effective half
wave. Sections 5.1 and 5.2 of the report show why individual rib placement
and inter-ring buckling at a land require separate evidence. A uniform
stiffness cannot distinguish these details. Check local strength,
crippling, imperfections and discrete load transfer before design use.

## Add six longitudinal weld lands

Use the same drawing and boundary conditions for Design 1. Replace the
acreage at the six seams with **4 in wide, 0.325 in thick** strips, flush
with the smooth skin face. Reflect the land offset along with the ribs.
This is the second, smeared comparison in [Tables 2.1 and 6.2 of
NASA/TM-2010-216876](https://ntrs.nasa.gov/citations/20110004012).
Individual stiffener positions belong to the third, detailed comparison.

```bash
uv run --extra solver python benchmarks/weld_lands.py --study
```

Use [the actual strip boundaries](../user-guide/lands.md), retain
multiples of six for linear equilibrium and admit every perturbation order
through the cutoff. The leading order is 12 in all the cases below. The
shape contains many other orders. Only 45% of the reference work is at
order 12 for the outward case at the highest resolution.

| Elements | Highest order | Inward (kip) | Outward (kip) | Inward pickup | Outward pickup |
|---:|---:|---:|---:|---:|---:|
| 24 | 24 | 2840.8 | 4201.4 | 2.316 | 2.307 |
| 24 | 48 | 2788.5 | 4067.9 | 2.308 | 2.297 |
| 24 | 96 | 2735.8 | 3959.6 | 2.304 | 2.291 |
| 24 | 120 | 2720.3 | 3942.8 | 2.304 | 2.290 |
| 24 | 180 | 2708.2 | 3932.9 | 2.305 | 2.290 |
| 24 | 240 | 2707.1 | 3924.7 | 2.304 | 2.289 |
| 48 | 240 | 2706.8 | 3923.2 | 2.304 | 2.289 |
| 72 | 180 | 2707.9 | 3931.3 | 2.305 | 2.290 |
| Published smeared with lands | | 2693 | 4077 | | |
| Published detailed, including end bands | | 2487 | 3329 | | |

Pickup is the [ratio of mean meridional line forces](../user-guide/lands.md#how-much-force-does-the-land-pick-up)
at midspan. The land carries more than twice the force per unit width
despite its much lower bending stiffness. The inward and outward results
at 48 elements and order 240 differ from the published smeared values by
+0.51% and −3.77%, respectively. The outward result at order 48 looks
closer to the published load but drops a further 3.5% under refinement.

### Check what remains unresolved

In the listed trial spaces the largest eigenpair residual is below
\(2\times10^{-6}\). The linear equilibrium under the sixfold load also
balances all tested symmetry-breaking orders to within \(2\times10^{-12}\).
That result alone could be misleading. Test the next two **multiples of
six** separately. With 24 elements, the inward imbalance reaches 0.0063 at
order 120 and rises to 0.0199 at order 240. More harmonics can resolve
a shorter wave while still leaving local residual forces near a sharp
edge. The table records predictions within specific finite spaces.
It leaves the sharp transition unresolved.

Run with `--ends` to add plain end lands separately. At 24 acreage
elements and order 48 the predictions change to 2760.7 and 4067.6 kip.
This check keeps the smeared acreage and cannot measure the effect of
individual stiffener placement. Keep that difference in view when
comparing with the last row of the table. The published detailed results
are lower than the Fourier predictions for both placements.

### Can the branch turn before a different mode appears?

Run `uv run --extra solver python benchmarks/weld_lands.py --trace --study`.
This second calculation traces the [updated elastic branch](../user-guide/continuation.md)
to its first turning point. At each accepted state it tests every order
from zero to the listed cutoff and refines the first loss of positive work.
The load is a compression magnitude in kip. These are Tensyl predictions
for the six axial lands, without end bands.

| Elements | Highest order | Inward loss at turn | Outward first loss | Outward turn |
|---:|---:|---:|---:|---:|
| 24 | 24 | 2757.80 | 3999.13 | 4000.66 |
| 24 | 48 | 2684.79 | 3869.48 | 3872.53 |
| 48 | 48 | 2684.35 | 3868.24 | 3871.29 |
| 24 | 96 | 2615.09 | 3806.23 | 3809.54 |
| 48 | 96 | 2614.66 | 3804.84 | 3808.11 |

For inward ribs the first sampled loss coincides with the turn. The
dominant order is 12. For outward ribs order 9 dominates and appears
before the turn. A perturbation restricted to sixfold symmetry would
exclude this mode. The gap to the turn is smaller than the change with
angular refinement. Even in the final row the next two multiples of six
give residuals of 1.00% and 1.16% just before loss. Use this exercise to
choose the trial space. The critical loads remain sensitive to truncation.

The first 48-element runs at cutoff 48 stalled in the mode search. At
847.53 kip with inward ribs the first four normalized work ratios span
0.547025–0.547098. The lowest two differ by about 0.00000001. The
restarted Lanczos search now retains up to 72 vectors on zoned shells,
with a size-dependent limit for larger models. It still checks the
residual against the original tangent. The regression checks the lowest
work ratio and allows the two nearly coincident modes to exchange order.

## Replay both tables and selected land designs

Run `uv run --locked --extra solver python benchmarks/weld_lands.py --tables`
for all twelve published comparisons. Use `--trends` instead to include 30
more drawings from the ranges in Figures 4.1 through 4.6. Each JSON line
reports one attempt. Compare the signed fractional difference only where
NASA tabulates a load. Predictions are linear compression magnitudes in kip.
A failed solve leaves a record and makes the command exit unsuccessfully.

Use `--elements 48 --order 240` for a finer replay. Uniform walls use
orders 0 through 60 for stability. With lands, equilibrium includes every
sixth order up to the chosen cutoff and stability includes every order.
The wider check adds two multiples of six. A match to a published load
alone cannot establish equilibrium at a sharp edge.

At widths of 1 and 6 in, compare gauges of 0.15, 0.20, 0.325 and 0.40 in.
For a 4 in wide strip of 0.325 in stock, move the center from outer faces
flush (0) through coincident midsurfaces (0.5) to inner faces flush (1).
These last comparisons use inward ribs. Check the direction of the change
and where the trend reverses. The plots give no precise pointwise targets.

### Twelve comparisons at 48 elements

The uniform shell uses every trial order through 60. The landed shell
uses equilibrium orders 0, 6, …, 240 and every trial order through 240.
The final column is the relative free force imbalance after adding 246
and 252 to the equilibrium test. Compression magnitudes are in kip.
Error is the landed prediction divided by its STAGS counterpart minus one.

| Design | Ribs | Uniform STAGS | Uniform Tensyl | Landed STAGS | Landed Tensyl | Error | Wider imbalance |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | Inward | 3034 | 3024.71 | 2693 | 2706.76 | +0.51% | 1.32% |
| 1 | Outward | 4429 | 4418.65 | 4077 | 3923.17 | −3.77% | 1.34% |
| 2 | Inward | 4898 | 4886.05 | 4326 | 4363.77 | +0.87% | 1.14% |
| 2 | Outward | 7079 | 7062.85 | 6532 | 6272.85 | −3.97% | 1.19% |
| 3 | Inward | 698 | 690.66 | 599 | 607.27 | +1.38% | 0.65% |
| 3 | Outward | 932 | 921.95 | 888 | 895.95 | +0.90% | 0.66% |

All six landed cases fail the default 0.1% wider force check. The
eigenpair residuals are below 0.00001 in the tested spaces. This is
why a small eigenpair residual cannot establish the accuracy of the
prestress field. Use the loads as numerical comparisons pending further
refinement. No knockdowns or measured imperfections enter these results.

The selected variations also show why a single land penalty is difficult
to transfer. With a six-inch strip at 24 elements and order 96, Design 1
falls from 2582 to 2457 kip as gauge increases from 0.15 to 0.325 in,
then rises to 2489 kip at 0.4 in. Design 3 rises from 525 to 631 kip over
the same interval. With four-inch strips, moving the 0.325 in stock from
outer faces flush to inner faces flush increases the predicted load for
each inward design. These are exploratory trends. All 30 extra drawings
also exceed the default wider force tolerance.

The repository stores 54 numerical baselines in
`benchmarks/weld_lands.jsonl`. Each line identifies the solver revision,
drawing, mesh, retained and trial orders, result, angular status and elapsed seconds. The NASA PDF used for the
transcription has SHA-256
`ee1bf984619e5182f13c7f484e21d013e937ab0fb0ef361c117387a21e2c51ea`.
Use the following commands to check solver drift. A successful regression
can include a known unresolved angular check.

```sh
uv run --locked --extra solver python benchmarks/weld_lands.py --trends --check
uv run --locked --extra solver python benchmarks/weld_lands.py --tables --elements 48 --order 240 --check
```

## Does increasing the land gauge help?

The six gauges in `benchmarks/land_gauges.csv` vary only the flush land
thickness (in) and its resulting offset in inward Design 1. The 24-element
mesh, restraints and 1,000 kip compressive increment match the comparison
above. Critical load is in kip, shortening in inches and the signed jump
in midspan hoop moment (land minus panel) in lbf in/in. Pickup is the
ratio of mean axial forces. Family is the cyclic phase index.

The initial experiment used Tensyl at `daee39a`. The independent angular
check split one 60 degree sector at the edges, with polynomial degrees 8
on the land and 20 on the panel. Cubic Hermite traces share radial slope.
In-plane slopes may differ. Jacobi bubbles complete the polynomials. The
enriched prototype added periodic Bernoulli terms of degrees 2 through 4,
omitting degree 2 in radial motion. Both used the same shell energy and
examined all four independent cyclic families. These are numerical reference
values on the same meridional mesh. NASA's section 4 describes the physical
trade. The six rows per method were calculated here.

At order 48 ordinary Fourier gives the 0.300 in land an 18.25 kip advantage
over 0.325 in. The polynomial check favors 0.325 in by 20.49 kip. Test the
direction of this change alongside the load on the nominal drawing. The
outward discrepancy in the smeared comparison remains open.

The [comparison with Fourier plus local polynomials](wavelet-lands.md) repeats
the six gauges with ribs on either face. It also checks what happens when
two buckles nearly coincide and the first one changes with refinement.

## Bonded edge functions on the same meridian

The production comparison at revision `dbefef0` uses 24 elements,
a 1,000 kip compression increment and all trial orders through 48 on
the landed drawings. The table reports estimates in kip from the
linearized pencil. The NASA columns use the smeared STAGS calculations
in Tables 2.1 and 6.2 cited above.

| Design | Inward | NASA inward | Outward | NASA outward |
| --- | ---: | ---: | ---: | ---: |
| 1 | 2,693.05 | 2,693 | 3,907.18 | 4,077 |
| 2 | 4,324.34 | 4,326 | 6,235.34 | 6,532 |
| 3 | 598.24 | 599 | 861.62 | 888 |

The outward shortfall remains for all three drawings. The
[Design 1 work comparison](wavelet-lands.md#what-can-explain-the-outward-difference)
separates the change with lengthwise refinement from the sensitivity
to how much force the land carries. The source model,
element idealization and numerical resolution still need separate
investigation. These comparisons do not supply a knockdown factor.

| Design 1 inward gauge (in) | Order 24 (kip) | Order 48 (kip) | Order 48 pickup |
| ---: | ---: | ---: | ---: |
| 0.200 | 2,585.62 | 2,585.53 | 1.42963 |
| 0.250 | 2,626.70 | 2,626.58 | 1.77891 |
| 0.300 | 2,672.72 | 2,672.58 | 2.12839 |
| 0.325 | 2,693.20 | 2,693.05 | 2.30337 |
| 0.350 | 2,710.76 | 2,710.57 | 2.47852 |
| 0.400 | 2,734.87 | 2,734.67 | 2.82925 |

The 0.300 and 0.325 in estimates straddle an illustrative 2,680 kip
requirement. Their separation at order 48 is 20.47 kip. Both still
exceed the default relative motion check when tested through order 72.
Across all 48 patterned runs, 39 exceed 0.001 on this check, even though
all correction work fractions are below 0.0001. Keep these estimates
for comparison. They cannot establish a verified design choice.

The 54 records in `benchmarks/enriched_lands.jsonl` include the six
uniform baselines, the landed cases and the width, thickness and offset
variations. Each row retains its revision, elapsed seconds and process
peak resident bytes so far. The first order-48 gauge took 9.53 s, including
compilation for the new shapes. The next five took 2.21 to 3.12 s each.
Order 48 used 3,450 equilibrium coordinates before constraints. The
full process peaked at 5.19 GB. Perturbation vectors are larger because
their modes can break the sixfold symmetry. Run the following from the
repository root to regenerate the comparison.

```bash
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run python benchmarks/enriched_lands.py
```

### Independent nonlinear checks

`tests/test_enriched_path.py` applies −12,000 Pa times a load factor to
an eight-element cylinder with a 2 m radius, 16 m length and 10 mm skin.
Two 240 mm wide strips replace the skin with 8 mm stock. The order-six
cyclic and full-circle searches bracketed the order-three loss between
0.83496 and 0.83594. Continuation gave 0.83590. With ordinary waves
through 48 the bracket was 0.83789 to 0.83887. This checks two angular
representations and the search path on one mesh. Both calculations
use the same elastic shell kinematics.

The automatic direct search used perturbation orders through 7 and
then 10. It tested 12 and 13 equilibrium samples and returned a midpoint
of 0.83545 on each pass. Continuation tested 14 samples on each pass and
returned 0.835898 and 0.835898 to six decimal places. The wider mode
residuals were 0.00433 in both searches. These runs used
`Accuracy(max_order=10, motion=0.1, work=0.01)` to isolate the effect
of the force criterion. They do not demonstrate convergence at the
default motion and work thresholds. The continuation test retains both
the omitted force and the equilibrium check used for the decision.

## What drives a motion flag?

Run `uv run --locked --extra solver python benchmarks/sizing_pilot.py`.
The saved `benchmarks/sizing_pilot.jsonl` contains 21 fixed-basis attempts
from the production equations at `b2b626f`. The mesh has 24 elements.
The applied load is the same 1,000 kip compression for every linear
prestress calculation. Some loads exceed the predicted instability.
Treat those stress readings only as linear comparisons.

At order 48, all seven largest predicted corrections were in radial
slope one element inside a clamped end. The reported metric multiplies
that slope by 162 in. For the 0.325 in inward Design 1, the order 24
prediction was 0.781% and the observed change at 48 was 0.801%.
The displacement field really did change. At midspan and 30 degrees
the inward stringer fiber stress changed by just 0.0084 psi.

| Drawing | Width, thickness (in) | Order 48 (kip) | Order 96 (kip) |
| --- | --- | ---: | ---: |
| 1 inward | 4, 0.300 | 2672.578 | 2672.387 |
| 1 inward | 4, 0.325 | 2693.051 | 2692.874 |
| 3 inward, eccentricity 1 | 4, 0.325 | 735.330 | 735.251 |
| 2 inward | 1, 0.150 | 4431.292 | 4431.292 |
| 2 inward | 4, 0.325 | 4324.336 | 4324.238 |
| 1 outward | 4, 0.325 | 3907.182 | 3905.719 |
| 3 inward, held out | 1, 0.400 | 674.077 | 674.073 |

The two narrow lands failed the order 24 angular projection check for
buckling. Both failures remain in the file. Between orders 48 and 96 the
largest absolute change in load was 0.0375% of the order 48 value.
The mid-bay stringer changes were below 0.056 psi. These seven comparisons
cannot establish the peak stress, nonlinear capacity or the cause of
every archived flag. The earlier archive at `dbefef0` used a different
force normalization. Compare motion directly and keep its force counts
separate. Use `benchmarks/six-lands.yaml` for the nonlinear service example.

### Compare the compressive stringer peak

Run `uv run --locked --extra solver python benchmarks/sizing_peaks.py`.
The stored comparison in `benchmarks/sizing_peaks.jsonl` uses the
production solver at `389a0a9`. It searches the acreage at both stringer
fibers, including both limits at each element boundary. Each field uses
256 angles per repeat and four points per element. The order 48 field
also uses a separate grid of 512 angles and seven points per element to
check for missed extrema. Compression is negative.

| Drawing, width × thickness (in) | Peak at 48 (psi) | Peak at 96 (psi) | Decision at 48 |
| --- | ---: | ---: | --- |
| 1 inward, 4 × 0.300 | −11,969 | −11,992 | Changing at competing locations |
| 1 inward, 4 × 0.325 | −11,890 | −11,925 | Changing at competing locations |
| 3 inward, 4 × 0.325, eccentricity 1 | −24,754 | −24,447 | New correction warning |
| 2 inward, 1 × 0.150 | −9,226 | −9,225 | Settled |
| 2 inward, 4 × 0.325 | −9,119 | −9,141 | Settled |
| 1 outward, 4 × 0.325 | −22,828 | −22,875 | In the edge transition |
| 3 inward, 1 × 0.400, held out | −26,015 | −26,020 | Settled |

On Design 1 with a 0.325 in inward land the order 24 and 48 extrema
differed by 5.3 psi. Comparing the fields at both peak positions gave
69.6 psi, above the ordinary 0.5% tolerance. Increasing the reporting
density on the same field changed the peak by less than 0.02 psi.
More reporting points alone would have missed the problem.

Three peaks settled. Each changed by less than 0.25% at order 96.
The eccentric Design 3 peak changed by 1.24% and remained an estimate.
Across these same seven linear cases, the largest order 48 to 96
mid-bay changes in N11, M11 and inward skin stress were 0.012 lbf/in,
0.0004 lbf·in/in and 0.157 psi, rounded up. These comparisons measure
angular sensitivity at fixed meridian mesh. They cannot establish
physical accuracy at the weld toe, local buckling capacity or adequacy
of a particular allowable.

### Recheck the nonlinear service readings

In `benchmarks/six-lands.yaml`, the order 24 prediction put the largest
correction one element in from the end of the wall. Order 48 put it one
element in from the start. The same two radial slopes were tied at each
level. The predicted correction fell from 0.755% to 0.164% and the observed
change at order 48 was 0.783%. The strict motion threshold is 0.1%.

| Midspan reading under 1,000 kip | Order 24 | Order 48 | Order 96 replay |
| --- | ---: | ---: | ---: |
| Land center N11 (lbf/in) | −3250.847 | −3250.842 | −3250.841 |
| Bay center N11 (lbf/in) | −1407.256 | −1407.259 | −1407.262 |
| Inward stringer fiber at bay center (psi) | −9982.349 | −9982.359 | −9982.363 |

All three readings settled at 48. Of 92 sampled strength extrema,
31 settled, 45 intersected an edge transition, 13 needed denser
reporting and three changed too much. For the wider independent
comparison set `max_order: 96`, `min_pairs: 16` and `max_pairs: 16`
on the service job. A comparison of the readings above still leaves
the meridian mesh and the smeared constitutive law unchanged.

### Cost of a service sweep

Use `uv run --locked --extra solver python benchmarks/enriched_sweep.py --verify`.
The baseline used the same eight drawings and pull case at `dbc3e66`.
The check at twelve pairs runs after timing and memory measurement.

| Local arm64 run | Candidate evaluations | Equilibrium solves | First (s) | Warm median (s) | Peak RSS (GB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original stopping rule | 24 | 64 | 13.19 | 2.79 | 1.67 |
| Independent readings, `389a0a9` | 16 | 32 | 7.57 | 1.29 | 1.13 |

The warm time is the median of two repeats after the first call.
Three drawings previously stayed pending. The new rule verified all
eight rim displacement constraints and selected candidate 0, the
lightest. At twelve pairs all eight were still feasible and the largest
relative change in rim displacement was 0.0051%. This is one service
workload on one machine. Timings exclude the independent replay.
