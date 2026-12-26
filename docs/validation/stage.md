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
The table gives the second end of each bracket, farther along the
applied load path. Use the stable end when checking a lower bound.

| Test | Elements, coarse to fine | Coarse | Doubled | Quadrupled | Order |
|---|---|---:|---:|---:|---:|
| Isolated dome instability, MPa | 10, 20, 40 | −2.20545 | −2.18745 | −2.18649 | 2 |
| Installed static divergence, MPa | 60, 120, 240 | −2.21166 | −2.19381 | −2.19285 | 2 |
| Installed static divergence from ascent, MPa | 60, 120, 240 | −2.20724 | −2.18936 | −2.18841 | 2 |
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
The original refinement in `c0c5726` kept the liquid inventory fixed.
The table uses `90c709b` with both levels prescribed before the solve.
On the 240-element mesh the ascent bracket ran from −2,188,403.61
to −2,188,405.04 Pa. The earlier inventory calculation gave −2.18849 MPa.
This change in load model affects only the ascent row.
Check the wet transitions and the signed support load with
`tests/test_stage_fluids.py`.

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

[Plain chain sweeps](../user-guide/design-sweeps.md) solve one design
and load case per worker. Explicit rings use a sparse solve for each
valid drawing. On the five-part, 40-element model in `benchmarks/stage.py`,
the table calculation processed 143 drawings per second for 256 gauges.
Individual replay gave 141 per second and agreed at the probe within
10⁻⁹ relative. The machine and software versions are given below.

At 40 and 320 elements, sparse direct corrections took 0.067 and 0.458 ms,
compared with 0.674 and 1.436 ms for span elimination. The solver uses
direct corrections through 2,048 free coordinates and retains separate
interior and ring checks for stability. The sign test first
factors each shell interior, then the condensed stiffness on up to 512
ring coordinates. Above 256 ring coordinates, it also checks that two
dense coupling arrays fit in 128 MiB. Beyond either limit it searches
the full sparse matrix for its least eigenvalue. A mode confined to
one interior can still govern. Setup, Numba compilation
and each complete capability search have different costs. These timings
are observations on one machine. Use the scripts on the target hardware
before estimating an optimization campaign.

### Two partially filled tanks with a common dome

Run `uv run --extra solver python benchmarks/patterned_stage.py single --repeat 3`
for the service state. Repeat with `uniform` and `seams`. For complete
paths run `uv run --extra solver python benchmarks/numba_core.py stage_uniform stage_lands stage_pads`.

The three drawings share 60 meridional elements, liquid levels at
1.9666667 and 3.8 m, acceleration and
1,500 N of axial compression. The first has uniform acreage. The second
adds six weld lands. The last also connects the skirt on four finite
pads and places the compression on one arc. The test applies an extra
−50 kPa across the common dome in two intervals after the service preload.
The support at the base of the skirt reacts the thrust.

The measurements used ten Numba threads on an Apple M5 Pro with Python
3.12.13, NumPy 2.5.1, SciPy 1.18.1, Polars 2.2.0 and Numba 0.68.1.
Each drawing started in a new process with the compiled cache available.
The service column gives the median of three warm solves. The pressure
path includes the preload and tests every order through six. Warm path
times are medians of five repeats. Peak resident memory covers the
complete path process in decimal MB.

| Drawing | Service orders | Free coordinates | Service (s) | First path (s) | Warm path (s) | Path peak (MB) | Base reaction (N) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform | 0 | 363 | 0.016 | 0.199 | 0.121 | 206 | 91,706.58 |
| Six lands | 0, 6 | 1,071 | 0.569 | 4.846 | 4.682 | 650 | 91,718.66 |
| Lands, pads and one arc | 0–6 | 4,655 | 1.089 | 4.974 | 4.747 | 643 | 91,728.66 |

Each search reached the tested bound. The service reaction includes
wet weight, dry weight, equipment and compression. The largest difference
from their independent sum was 9.8 × 10⁻⁹ N. A central difference
of the pressure force checks the tangent at fixed liquid level, with
and without an overridden wall pressure.

In earlier work the analyst supplied mass and the solver moved the
liquid level to retain it. For the same fixed levels as in this table,
the previous solver took 0.142, 7.460 and
9.640 s per path on this machine. These measurements leave angular
and meridional convergence open.

The earlier angular refinement below used ordinary Fourier and a moving
liquid plane. The guard and force normalization have since changed.
For a fresh check with prescribed levels, set `enrichment: off` in the
accuracy mapping of the [automatic service example](../user-guide/studies.md#control-angular-accuracy)
with at most eight positive orders. The first check tests the fourth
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
attachment pads or localized ring load. Both liquid levels stay fixed.
The equilibrium repeats over one sector. A buckling perturbation can
still break that symmetry.

Run `uv run --extra solver python benchmarks/patterned_stage.py seams --enrichment fixed --repeat 3`
to add angular functions at the edges of the six lands. Use the service
settings above for the other two rows.

| Equilibrium | Free coordinates | Angular points | Warm service (s) | Peak (MB) | Hoop force (N/m) |
|---|---:|---:|---:|---:|---:|
| Uniform | 363 | 1 | 0.016 | 200 | 100,009.31 |
| Six lands, Fourier | 1,071 | 49 | 0.569 | 280 | 116,746.75 |
| Six lands, enriched sector | 3,195 | 85 | 1.210 | 436 | 100,003.77 |

Reaction balance alone cannot verify a local output. Compare the hoop
force at the same probe, then refine both approximations. The archived
full-ring and reduced-sector comparison in
`benchmarks/enriched_workflows.jsonl` used the earlier liquid model.
Its two enriched hoop forces agreed within 2 × 10⁻¹⁰ relative.
Keep that comparison separate from the prescribed-level measurements.

### Check the sizing decision

A separate cylinder with three lands checks the progressive sweep.
Run `uv run --extra solver python benchmarks/enriched_sweep.py --verify`.
The eight drawings took 32 angular solves. All met the end displacement
constraint and candidate 0 was lightest. Replaying all eight with
twelve pairs through order 36 preserved that choice. The largest
relative change in end displacement was 5.09 × 10⁻⁵. With the compiled
cache available, the sweep alone took 0.647 s on the first pass and
0.568 s warm, with a process peak of 219 MB.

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
