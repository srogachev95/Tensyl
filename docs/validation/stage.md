# Stage capability checks

The [stage drawing](../user-guide/stage.md) has one common dome, two
tanks, an unpressurized skirt and orthogrid barrels. The following numbers
are calculations on that drawing. They illustrate how much the restraint,
operating preload and spatial resolution affect a test. They contain no
imperfection knockdown or flight margin.

## Compare fixtures

The isolated dome has a clamped rim. The two installed tests transmit
pressure thrust through the lower barrel to the skirt support. Only the
second installed test has propellant, dry inertia and ullage pressure.
The pressure column is a change to the signed differential. The operating
pressure varies over the wall. Read the total at the station of interest.

| Test | Elements, coarse to fine | Coarse | Doubled | Quadrupled | Order |
|---|---|---:|---:|---:|---:|
| Isolated dome instability, MPa | 10, 20, 40 | −2.20545 | −2.18745 | −2.18649 | 2 |
| Installed static divergence, MPa | 60, 120, 240 | −2.21166 | −2.19381 | −2.19285 | 2 |
| Installed static divergence from ascent, MPa | 60, 120, 240 | −2.20733 | −2.18945 | −2.18849 | 2 |
| Isolated lower barrel compression, MN | 12, 24, 48 | −17.08820 | −16.60125 | −16.56019 | 4 |
| Shallow spherical cap instability, kPa | 16, 32, 64 | −258.622 | −258.620 | −258.620 | 2 |

For the first four rows the study doubled the requested intervals from
8 to 16 at fixed mesh, then extended the perturbation basis from 0–18
to 0–28 at the doubled mesh. Both changes preserved the reported brackets.
The shallow cap used 0–6 and 0–12. Every load bracket was narrower than
one part in a million of the event load. Spatial error can be much larger.
The first barrel refinement changed the load by 2.85%. The second
changed it by 0.25%. The plateau in the number of circumferential waves
does not establish the accuracy of the smeared grid. Check its pitch and
member depth against the recovered wavelengths.

The remote support leaves a pressure edge free to move radially and
axially. The linearized load is nonsymmetric. The solver found a static
singularity and checked the right and left residuals and the real
two-phase displacement perturbation. This test cannot rule out a dynamic
loss of stability. In the separate bounded job −50 kPa is only the last
tested pressure. The search returns no event for that job.

A coarse upper trial on the isolated dome first indicated orders zero
and one. Rechecking every order at the intermediate states revealed
the earlier order-two crossing. An algorithm that retained only orders
zero and one during refinement missed that event. A loss and recovery
between successive samples can still escape the search.

## Reproduce the evidence

Use the solver extra and the same interpreter for the tests and benchmarks.
The drawing and solver used for refinement are in `c0c5726`. The following
revision `3a204d6` adds tests for empty inventory, overfill, missing mass,
wet transitions and recovery of the skin and rib loads.

```bash
uv run --locked --extra solver pytest -q tests/test_stage*.py
uv run --locked --extra solver python benchmarks/stage_refine.py
uv run --locked --extra solver python benchmarks/stage_comparison.py
uv run --locked --extra solver python benchmarks/stage.py
uv run --locked --extra solver python benchmarks/assembly.py
uv run --locked --extra solver python benchmarks/pressurized_cylinder.py --refine
```

| Question | Evidence | Limit |
|---|---|---|
| Is the junction reduction safe? | Direct matrix assembly, back substitution and a zero crossing confined to the interior. | A positive ring matrix alone cannot exclude interior loss. |
| Are pressure surfaces closed? | The aft volume is 2π m³. Equal face pressures cancel on the common dome. The cone test measures the axial projection of its wall. | Inspect the actual seal path and any unassigned gap. |
| Does pressure follow the wall at a fixed level? | Opposite accelerations reverse the support load. Central differences check the pressure tangent. One-sided tests place the plane on a mesh node. | Single free plane, uniform density and monotone wet meridians. |
| Can a cut support be reused? | A preloaded dome repeats the installed state. A small added load changes its displacement by the full-model increment within 10⁻⁵ relative. A parallel barrel supplies the analytic cross-cut stiffness. | Omitted hardware stays tangent-linear. A crossing partial fill needs a prescribed pressure reference. |
| Is the local load split consistent? | Integrate the two skin stresses and add the centroid forces, moments and eccentricities of both grid families at u = 0.32. | Nominal section stresses exclude fillets, contact and local crippling. |
| Are the shell results independent of this implementation? | [Full-circumference CalculiX fixtures](../theory/branched-shells.md#independent-shell-comparison) compare displacement, thrust, branch transfer and a buckling eigenpair. | The independent check covers linear response and an unloaded buckling prediction. |

The existing [pressurized-cylinder check](pressurized-cylinder.md)
at 20 psi reproduced 18,316.70 and 18,698.58 lbf/in for the inward grid,
free and fixed rotation respectively. Both had order eight. These are
externally applied line loads, separate from the pressure thrust.

## Timing and replay

On the development Mac with Python 3.12.13 and JAX CPU, the 160-element
chain measured 449 warm design and load pairs per second at `87190cc`
and 465 after adding the stage path. With the stability scan through
order 80 the corresponding rates were 121 and 122. The stage benchmark
uses a different problem and one probe. The 40-element five-part model
measured 129 drawings per second for 256 gauges. Replaying each drawing
individually agreed at the probe and gave essentially the same throughput.
The table interface streams bounded groups and preserves drawing IDs.
The nonlinear solves within a group run individually.

At 40 and 320 elements, sparse direct corrections took about 0.07 and
0.46 ms, compared with 0.65 and 1.35 ms for span elimination. The
solver uses direct corrections through 2,048 free coordinates. It retains
the separate interior and ring checks for stability. The sign test first
factors each shell interior, then the condensed stiffness on up to 512
ring coordinates. Above 256 ring coordinates, it also checks that two
dense coupling arrays fit in 128 MiB. Beyond either limit it searches
the full sparse matrix for its least eigenvalue. A mode confined to
one interior can still govern. Setup, JAX compilation
and each complete capability search have different costs. These timings
are observations on one machine. Use the scripts on the target hardware
before estimating an optimization campaign.

### Two partially filled tanks with a common dome

Run `uv run --locked --extra solver python benchmarks/patterned_stage.py single --capability`.
Repeat in fresh processes with `uniform` and `seams`. The three drawings
share 60 meridional elements, liquid levels at 1.9666667 and 3.8 m, acceleration and
1,500 N of axial compression. The first has uniform acreage. The second
adds six weld lands. The last also connects the skirt on four finite
pads and places the compression on one arc. The test applies an extra
−50 kPa across the common dome in two intervals after the service preload.
The support at the base of the skirt reacts the thrust.

The historical moving-level measurements below used Python on an arm64 Mac with JAX on the CPU.
Preparation excludes parsing. The first solve includes compilation.
The warm measurement is the median of two repeats. The pressure path
includes the preload and uses every perturbation order through six.
Peak resident memory covers the whole process.

| Drawing | Service orders | Free coordinates | Prepare (s) | First (s) | Warm (s) | Path (s) | Peak (GB) | Base reaction (N) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform | 0 | 363 | 0.45 | 0.70 | 0.036 | 0.54 | 0.39 | 91,687.59 |
| Six lands | 0, 6 | 1,071 | 0.30 | 3.14 | 1.68 | 24.20 | 2.55 | 91,699.71 |
| Lands, pads and one arc | 0 through 6 | 4,655 | 0.32 | 7.62 | 6.05 | 21.70 | 2.57 | 91,699.71 |

All three searches returned `tested_bound`. This comparison fixes the
orders for timing. It leaves angular and meridional convergence open.
The reaction includes wet weight, dry weight, equipment and compression.
It agreed with that independent sum to within 0.000001 N in each run.

Projecting the pressure derivative at every quadrature angle before
summing the face terms cost 17.08 s warm, 81.73 s for the path and
8.45 GB on the single-arc drawing. Combining the face terms by element
before projection gave the times above. The base reaction and mid-barrel
hoop force agreed between the two calculations to within 10⁻¹⁰ relative.
A separate central difference of the pressure force checks the tangent
at fixed liquid level, both with and without an overridden wall pressure.

The following earlier run used ordinary Fourier. Set `enrichment: off` in the accuracy mapping of the [automatic service example](../user-guide/studies.md#control-angular-accuracy)
with at most eight positive orders. The guard and force normalization have since changed. The first check tests the fourth
order from the pad pattern and the sixth from the weld lands. At the
next step the largest imbalance moves to the sixth order. At the last
step it moves to order nine, outside the retained space.

| Highest retained order | Largest imbalance at order | Relative force | Relative motion | Relative work |
|---:|---:|---:|---:|---:|
| 2 | 4 | 0.6973 | 1.2902 | 0.00971 |
| 4 | 6 | 0.0449 | 1.0000 | 0.00933 |
| 8 | 9 | 0.0117 | 0.5076 | 0.00272 |

The final Newton residual was below 10⁻⁹. All three angular checks
still exceeded their defaults. The service job returned `partial` and
`order_limit`. The mid-barrel hoop force changed by about 0.06% between
the fixed six-order replay and the eight-order run. That small change at
one probe does not establish the accuracy of the attachment response.

## Enriched equilibrium on the wet stage

The six-land service drawing above repeats every 60°. It has no
attachment pads or localized ring load. The two tanks retain their
partial inventories. Repeating sector equilibrium applies to this
loading. A buckling perturbation can still break the symmetry.

The following runs used the CPU on the same arm64 Mac. The two
enriched runs used the same input digest, mesh and retained orders
0 and 6. The first retained all six copies of each edge. The second
represented one sector. Both used the same ideal elastic sections.

| Equilibrium | Free coordinates | Angular points | First (s) | Warm (s) | Peak (GB) | Hoop force (N/m) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform | 363 | 1 | 0.72 | 0.036 | 0.37 | 100,005.08 |
| Six lands, ordinary Fourier | 1,071 | 49 | 2.96 | 1.43 | 0.87 | 116,741.86 |
| Enriched, full ring | 13,815 | 510 | 81.69 | 85.34 | 7.20 | 99,999.54 |
| Enriched, one sector | 3,195 | 85 | 5.31 | 3.43 | 1.71 | 99,999.54 |

The full ring ran once after compilation. Other warm entries are
medians of two repeats. Peak memory covers the Python process. The
base reaction of 91,699.70948 N agrees with the independently summed
wet and dry loads to within 0.000001 N. The two enriched hoop forces
agree within 2 × 10⁻¹⁰ relative. The ordinary six-land run gives the
same reaction with a different local force. Reaction balance alone
cannot verify a local output. These fixed-order timings do not
establish angular convergence or the cost of a full stability search.

The separate eight-drawing sweep recorded 24 candidate evaluations
over three levels. It took 13.69 s on the first pass and 2.82 s warm
at a process peak of 1.67 GB. Five drawings passed the service
constraint. The three lightest still needed refinement, leaving the
winner open. Times include the complete sweep.

The inputs, source revisions and measurements are recorded in
`benchmarks/enriched_workflows.jsonl`. Run from the checkout with the
solver dependencies installed. The full-ring baseline uses commit
`044a9bf` with one repeat. The reduced run uses `ff3ec49`.

```bash
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run python benchmarks/patterned_stage.py uniform
uv run python benchmarks/patterned_stage.py seams
uv run python benchmarks/patterned_stage.py seams --enrichment fixed
uv run python benchmarks/enriched_sweep.py
```

## A pressure step near a turn

The patterned cap check in `tests/test_enriched_path.py` uses a 1 m
sphere cut at 0.16 rad, with five elements, a clamped rim, a 2 mm
skin, E = 70 GPa and ν = 0.3. A single 0.25 rad strip from meridian
fraction 0.30 to 0.85 increases the local thickness to 2.05 mm.
The incremental pressure acts on the wall. The rim reacts the thrust.

A large load step found a negative tangent. The next load-controlled
solve failed inside the proposed bracket. Tensyl retains the rejection,
returns to the last stable point and reduces the step. Bordered
continuation can then follow the turn. An abandoned event bracket
prevents reporting a passed load limit.

The search through order 3 indicated −256.73 kPa. Through order 5 it
indicated −256.55 kPa. The work of the candidate mode changed sign
across the bracket. Its relative residual in a wider work test through
order 7 was 0.00352. Although the load changed by only 0.07%, the
motion in the highest retained wave still triggered
`coupled_basis_edge`. This example returns `unresolved`. Its purpose is
to exercise recovery and the independent mode check. It does not
establish an allowable external pressure.

## Separate the two lips of an interrupted joint

Run `uv run --extra solver python validation/scripts/stage_reference.py scratch72 --gaps --hoop 72 --spans 12`
with the validation environment installed. Repeat at 144 by 24 and 288 by 48
in new directories. The independent [CalculiX 2.23](https://www.dhondt.de/ccx_2.23.pdf)
S8R mesh joins two 1 m long cylinders of radius 1 m, thickness 10 mm,
Young's modulus 70 GPa and Poisson ratio 0.3. Clamp the bottom. Apply 1 kN
in tension to the top rim, first uniformly and then with intensity proportional
to \(1 + 0.8\cos\theta\). Four 10° gaps are centered at multiples of 90°.
Along the weld the two edges share nodes. Inside a gap they have separate node
numbers even where the coordinates coincide.

| Elements around | Uniform opening at 0°, nm | Eccentric opening at 0°, nm | Axial reaction, N |
| ---: | ---: | ---: | ---: |
| 72 | 77.08 | 138.71 | −1000 |
| 144 | 84.90 | 152.77 | −1000 |
| 288 | 88.18 | 158.67 | −1000 |

Opening is upper minus lower axial displacement at the joint. These are linear
reference runs. Reaction balances on all three meshes while the opening still
changes by nearly 4% on the last refinement. Keep refining before using it for
a 3% comparison. The input hashes and signed readings are in
`validation/artifacts/committed/interrupted`.


### Refine at the weld ends

The uniform sequence is deceptive. Raising the nominal angular count from
72 to 144 and the meridian count from 12 to 16 changes Tensyl's eccentric
opening from 143.72 to 144.63 nm. Both estimates miss much of the motion.
Refine the arc ends independently of the long smooth intervals.

`uv run --extra solver python benchmarks/interrupted.py` holds the nominal
counts at 36 around and 8 along each cylinder after the first run. Each
edge level bisects the element adjoining either side of an arc endpoint
and the meridian intervals approaching the ring. Use the same reference
script with `--gaps --graded` for the separate S8R results. It redistributes
nodes toward the joint and the weld ends with a power of 1.6 and integrates
the applied intensity on the resulting unequal top edges.

| Tensyl edge levels | Uniform jump, nm | Eccentric jump, nm |
| ---: | ---: | ---: |
| 0 | 78.17 | 140.67 |
| 1 | 83.84 | 150.86 |
| 2 | 87.15 | 156.81 |
| 3 | 88.90 | 159.97 |
| 4 | 89.80 | 161.58 |

| CalculiX elements around × along one cylinder | Uniform jump, nm | Eccentric jump, nm |
| ---: | ---: | ---: |
| 72 × 16 | 84.67 | 152.37 |
| 144 × 24 | 89.51 | 161.06 |
| 288 × 32 | 90.33 | 162.55 |

Each axial arc force at level four is within 0.001 N of 250 N for the
uniform case. The loaded side and opposite side of the eccentric case
carry approximately 377 and 123 N per arc. The last change in eccentric
opening is 0.99% in Tensyl and 0.91% in CalculiX, using each final value as
the denominator. The difference between the two final openings is 0.60%.
At level four Tensyl used 31,680 free coordinates. Peak process memory
for the sequence was about 4.1 GiB on the arm64 test machine. The two
solves took about 10 seconds each. The first timing includes preparation.
See `initial.jsonl` and `refined.jsonl` in the same validation directory.
Timing under concurrent work is indicative only.

### Compress the two cylinders

Leave the top free to contract and apply a total axial compression of
10 MN instead of the tensile test. Run
`uv run --extra solver python benchmarks/interrupted_buckling.py`.
Use `--gap-buckling --graded` with the standalone script for the right
half of the table. The two meshes are refined independently.

| Tensyl nominal counts and level | First factor | CalculiX counts | First factor |
| --- | ---: | --- | ---: |
| 36 × 8, level 0 | 0.999130 | 72 × 12 | 0.989704 |
| 36 × 8, level 1 | 0.991456 | 144 × 18 | 0.987683 |
| 36 × 8, level 2 | 0.987810 | 216 × 24 | 0.987239 |

Both first modes have dominant radial order six at the rim and the two
joint edges. The last two factors differ across solvers by 0.058%. A
dominant order check alone cannot establish agreement of a repeated mode
subspace. These comparisons cover the straight, equal-radius elastic
cylinders with a coincident interrupted tie. They leave curved holes,
offset joints under finite motion, thermal stress and nonlinear limit
loads outside the comparison. No test data or hardware knockdown enters
these calculations.


### Compare the angular trial spaces

A [finite trigonometric polynomial](https://mathweb.tifr.res.in/Documents/Publications/Lectures/tifr16.pdf#page=34)
that vanishes on an open interval vanishes everywhere. Imposing an exact
tie only on the connected arcs therefore calls for additional functions.
Run `uv run --extra solver python benchmarks/gap_trace.py`. The test
normalizes a compact cubic trace to unit opening. The enriched Fourier
trial space reproduces the trace to about \(6\times10^{-13}\).
Four local angular Hermite intervals give maximum error
\(3.9\times10^{-6}\), falling to \(4.6\times10^{-8}\) at sixteen.
Both representations allow the gap to open.

The surface drawing uses local interpolation because the same nodal
coordinates can stop at a free window edge. For each Cartesian displacement
component the angular space on one interval spans the constant, linear,
sine and cosine functions. Nodal values and slopes determine the
coefficients. A tensor product with the exact meridian interpolation
reproduces rigid-body displacement. This scalar trace comparison leaves
the relative cost of two assembled nonlinear junction formulations open.

### Two complete drawings

Run `uv run --extra solver python benchmarks/surface_studies.py` to replay
the YAML and JSON inputs for the common-dome and taper examples. These
are coarse workflow checks on synthetic properties.

| Common-dome joint, 1 kN eccentric load | Total mass, kg | Axial load on first connected arc, N |
| --- | ---: | ---: |
| Continuous rim | 1491.67 | 1000.00 |
| Four interrupted ties | 1491.67 | 377.38 |
| Alternating tied and elastic arcs | 1491.67 | 463.59 |
| Rim notches | 1486.24 | 378.02 |
| Windows with an intact rim | 1486.24 | 378.09 |
| Rounded windows | 1486.40 | 378.00 |

The continuous rim has one arc spanning the whole circumference. Each
other row reports only the first of four. In all six cases the axial
reaction is 1 kN. The straight window and notch remove the same mass.

In the taper example the largest sampled stringer ratio rises to 1.249
during cooldown and falls to 0.893 after pressure and thrust. Treat the
first crossing as a reason to revisit the restraint and the assumed
material limits. The calculation continues elastically after the crossing.
The proportional buckling estimate cannot establish usable thrust
capacity after that event. See
[the load history and its limits](../user-guide/drawings.md#branch-from-a-converged-state).
