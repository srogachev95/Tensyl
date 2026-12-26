# Search an orthogrid design space

Start with the [prepared wall example](prepared-wall.md). Suppose the shop
offers 81 skin gauges and 101 milling depths. To compare all 8,181 designs,
give each dimension its own axis. In this example the second dimension is
the total stock height, including the skin.

```python
import numpy as np

study = ts.OrthogridSweep(
    wall,
    skin_thickness=np.linspace(0.0015, 0.003, 81)[:, None],
    total_height=np.linspace(0.018, 0.035, 101)[None, :],
)
data = study.columns("D11", "areal_mass")
use = data["valid"] & (data["D11"] >= 3500)
if use.any():
    mass = np.where(use, data["areal_mass"], np.inf)
    best = study.design(int(mass.argmin()))
    check = ts.prepare(best)
    print(best, check.D[0, 0], check.validity.warnings)
```

The threshold of 3,500 N·m is an illustrative stiffness target.
It constrains the bending block at fixed midplane strain. Free in-plane
motion gives a different bending stiffness when the coupling block is
nonzero. Check actual restraints before using either value.

## Paired designs and large grids

An optimizer often supplies matching one-dimensional arrays. Two arrays
of length 100 define 100 paired candidates. The same arrays with shapes
(100, 1) and (1, 100) define 10,000. Unspecified dimensions, material and
rib side come from the baseline. The study owns a copy of each input axis.

`columns()` returns flat NumPy columns in C order. The last axis changes
fastest. Make a table directly with `pl.DataFrame(data)` if the client uses
Polars. Use `study.chunks("A11", "D11", size=8192)` to avoid collecting a
large product. Each chunk carries the global `candidate` index, the six
drawing dimensions, a boolean `valid` and the first error in `diagnostic`.
Invalid geometry keeps its row and receives NaN for the calculated values.
Missing density gives NaN for mass even with valid dimensions. The geometry
flag does not assess scale separation or strength.

The default output includes A11, A12, A22, A66, B11, B22, D11, D12, D22,
D66, As11, As22 and areal_mass. Symmetry and the orthogonal arrangement
fix the other entries. Use `ts.sweep` for a general cell builder and its
full validity report.

## Run a shared load envelope

```python
response = study.solve(
    membrane_force=[[-100_000, 0, 0], [-50_000, 25_000, 12_000]],
    moment=[0, 0, 0],
)
print(response.axial_force.shape)  # (81, 101, 2, 2)
```

The last two axes are load case and rib family (stringer then ring).
Each design uses one factorization across its cases. Supply `curvature`
instead of `moment` for prescribed bending. Forces act at the skin
midplane. The result contains all responses, so storage grows with the
product of designs and cases. Temperature stays fixed.

## Why the screening path is fast

For the two orthogonal blades, the [member energy](../theory/tangent-plane-homogenization.md)
reduces to scalar contributions. A rib of pitch p, centroid z and
centroidal bending stiffness EI adds EA/p, z EA/p and (EI + z² EA)/p
to the axial, coupling and bending entries in its direction. Its twist
is half the engineering twist in magnitude, so it adds GJ/(4p) to D66.
Apply these expressions to whole arrays. This avoids building beam
objects and multiplying rotation matrices for every design.

Run `uv run python benchmarks/designs.py` in a checkout to time preparation,
screening and a two-load envelope separately. The benchmark checks the
first thousand designs against individually prepared sections. These times
measure analytical sections. On the CPU described below, the warm
median for 100,000 orthogrids was 3.04 ms for mass and D11 and 55.2 ms
for two sets of section loads. Population setup took another 12.2 ms.
The separate shell timings below include equilibrium.

## Reuse an assembly at fixed geometry

On a [prepared assembly](equilibrium.md), use `with_sections` for a
single redesign. Keep the same physical reference radius, support
conditions and station coordinates. Supply only the sections that change.

```python
alternative = model.with_sections({"barrel": ts.prepare(study.design(47))})
result = alternative.solve(ts.Case(name="proof", pressure=40_000))
print(alternative.assembly.mass, result.at("barrel", u=0.5).radial)
```

The models share interpolation, integration points and assembly indices.
Each owns its stiffness, thermal data and linearization. Earlier solutions
remain attached to their original drawing. A change that also moves the
physical reference surface requires a new meridian.

## Change several parts on the same tank

In the [equilibrium example](equilibrium.md) both heads share a stock
gauge. Pair the two heads while varying the barrel independently. Use
a length-three column for the heads and a length-four row for the
barrel. The fourth barrel entry demonstrates a rejected candidate.

```python
sheet = ts.Skin(thickness=0.003, material=wall.material)
heads = ts.SkinSweep(sheet, thickness=np.array([0.002, 0.003, 0.004])[:, None])
barrels = ts.OrthogridSweep(wall, skin_thickness=[0.001, 0.002, 0.003, 0.0])
trade = model.designs({"aft": heads, "forward": heads, "barrel": barrels})
print(trade.shape)               # (3, 4)
print(trade.candidates())        # 12 rows including 3 rejected designs
selected = trade.design(1)
print(selected.assembly.mass)    # 393.083 kg
```

The same `DesignSweep` owns candidate IDs on a chain or a drawing with
explicit rings. Unpatterned chains without ring actions use the batched
equilibrium calculation. A patterned wall, a ring load or an explicit
connection calls the individual model for each valid candidate. Both paths
preserve the requested candidate order and report invalid rows.

For a chain with lands, Tensyl visits the designs in each chunk in
order of increasing mass. If density is missing, a varying thickness
can supply the order. With one gauge varying, the next drawing usually
differs by just one gauge step. The solver can reuse the
angular quadrature and basis on an unchanged layout. A new land width
changes that integration even on the same meridian mesh. The cache
belongs to one sweep and stores no material stiffness.

On an updated stability check the last converged mode for the same
case and basis provides a starting direction. Each new design still
has to pass its own equilibrium and stability checks. In the direct
search a positive factor below the candidate work ratio guards against
following a mode past a lower one. Above the band storage limit the
iterative estimate carries no such bound, so the sweep uses an
independent start. Tensyl works on one landed
design at a time so the large factors never multiply by the chunk size.

`trade.candidates(start=4, stop=8)` returns a slice of the Polars table.
`candidate` is a global, zero-based C-order index. Columns such as
`aft.thickness` identify the drawing dimensions. `valid` and `diagnostic`
describe construction errors. `mass` is null for invalid geometry or
missing density. A successful geometry check is only the first step.

For alternate materials or topologies, supply a `ts.SectionSweep` of
prepared sections. The `part.choice` column identifies the flat index
in that catalog. For example, `ts.SectionSweep([ts.prepare(cell) for cell
in cells])` accepts any of the [named patterns](rib-patterns.md).
Call `trade.design(i)` to inspect the full drawing and run a selected
design with the same equilibrium, stability and strength tools.

### Compare different grid layouts

Run the [grid comparison](../examples/scripts/grid_trade.py) to put
each of the 15 gallery drawings on the same joined tank. This includes
both bracing choices, the triangular and hexagonal layouts, Kagome
and three sandwich cores.

```bash
uv run --extra solver python docs/examples/scripts/grid_trade.py --pattern kagome --output /tmp/grids
```

`patterns.parquet` keeps all 30 pressure and design combinations. Open
`kagome.html` to inspect the selected model, or change its cases in
`kagome.yaml` and rerun with `tensyl run`. The sweep uses the gallery's
nominal member dimensions, offsets and additive section masses. The
physical integral `Orthogrid` drawing has its own crossing-volume
correction. Compare masses on the same manufacturing basis before
making a selection.

```python
probes = {"rib": ts.Peak("barrel", "axial_stress")}
```

Omit `member` to test both extremes of **every member**. `rib.member`
is the governing zero-based index in that candidate's own section.
Keep it with `rib.u`, `rib.side` and `rib.fiber`. A missing profile
makes the envelope unavailable. Request a specific known member to
evaluate that member alone. A tie uses the first member, then fiber
and sample in stored order. Roundoff can change the winning location
at symmetric peaks.

The gallery's Kagome, isosceles and star drawings all give 32.89 MPa
for the maximum rib stress magnitude at 80 kPa internal pressure.
These particular inputs produce the same smeared response. Use actual
bay and node geometry when comparing local stability. The sweep has
no way to distinguish those local failure modes.

## Solve many tanks at nonlinear equilibrium

Use the [same scalar probes](strength.md#follow-one-response-through-many-cases)
on a full sweep or a single candidate. Request just the quantities needed
for a design decision. Each equilibrium uses the full coupled ABD relation
on the order-zero meridian, including torsion. All parts retain their
original reference surfaces.

```python
cases = [ts.Case(name="fill", pressure=30_000),
         ts.Case(name="proof", pressure=60_000)]
targets = {
    "at_joint": ts.Probe("barrel", "N11", u=0.0),
    "ring_tip": ts.Probe("barrel", "axial_stress", u=0.1,
                         member="ring", fiber="inward"),
    "head_face": ts.Probe("aft", "von_mises", u=0.8, fiber="inward"),
}
trials = trade.solve(cases, probes=targets, size=16)
print(trials.select("candidate", "case", "mass", "converged", *targets, "diagnostic"))
replay = trade.design(1).solve(cases[1])
print(targets["at_joint"](replay))
```

Rows vary by case within each design. `valid` describes the geometry.
`converged` requires both a scaled force residual and a scaled displacement
correction at every load step. `positive_definite` tests the final
constrained order-zero tangent only. Use a separate
[Fourier search](stability.md) to check nonaxisymmetric loss.
A rejected row keeps its candidate, case and reason, with null readings.
A missing feature nulls only the affected probe and adds a diagnostic.
Include every required case when ranking candidates. Removing failed rows
before grouping can turn an incomplete design into an apparent winner.

For a large study, iterate over `trade.chunks(...)`. Set `start` and `stop`
to repeat the same design IDs on another worker. The range includes
`start` and excludes `stop`. In a plain shell sweep, `size` limits the
number of design and case pairs per chunk. Both `chunks` and `solve`
default to 1,024 pairs. The final chunk can be shorter. Changing the
number of rows does not require recompiling the solver.

With explicit rings, patterned walls or any ring load, including order
zero, `size` counts designs. Each design keeps all its cases together.
Here `chunks` defaults to 32 designs and `solve` passes 1,024 designs
per chunk unless you set `size`.

In a plain sweep, each worker takes one pair through the load steps,
Newton corrections and requested Fourier orders. The worker keeps just
that pair's bands. A larger chunk still takes more space for inputs,
displacements, probe recovery and the table. No numerical factor crosses
a design or Newton iteration. Load stepping and convergence limits are
the same as for a single nonlinear equilibrium.

Set `NUMBA_NUM_THREADS` before starting Python to limit the worker pool.
The first call compiles the kernels if the cache is empty. Set
`NUMBA_CACHE_DIR` to a writable directory to keep the compiled code
between runs. A read-only installation can use the user cache.

Two Python threads entering a parallel calculation in the same process
take turns. This protects the Numba workqueue from concurrent calls.
Separate processes can run in parallel. When distributing designs over
processes, set `NUMBA_NUM_THREADS=1` per process and start workers with
`multiprocessing.get_context("spawn")`. Forking after parallel work
has started can abort the child on Linux.

Run `uv run --extra solver python benchmarks/numba_core.py sweep32 sweep160 orders160 memory160`.
The tank has two ellipsoidal heads with a 2:1 axis ratio and a barrel.
Each drawing sees two pressures, so 128 designs give 256 design and
load pairs. The last two runs change only the row limit. In a separate
check, `benchmarks/assembly.py` replayed 24 drawings on each mesh
at both pressures. The largest relative difference at the three
probes was 5.23 × 10⁻¹⁴.

| Elements | Designs | Rows per chunk | Orders | First chunk (s) | Warm pairs/s | Peak (MB) |
|---|---:|---:|---:|---:|---:|---:|
| 32 | 512 | 128 | — | 0.088 | 12,500 | 205 |
| 160 | 256 | 64 | — | 0.107 | 2,736 | 210 |
| 160 | 128 | 32 | 0–80 | 0.117 | 924 | 226 |
| 160 | 128 | 256 | 0–80 | 0.311 | 1,105 | 228 |

These runs used ten Numba threads on an Apple M5 Pro with Python
3.12.13, NumPy 2.5.1, SciPy 1.18.1, Polars 2.2.0, Numba 0.68.1 and
llvmlite 0.50.0. Each row starts in a new process with compiled code
on disk. The first call covers one chunk after model preparation. The
warm rate uses the median of five full runs. Peak resident memory
includes imports, tables and all six calls. MB means a million bytes.

On the 32-element problem the first chunk took 16.97 s with
an empty cache and 0.100 s on repeating the same command in a
new process. Different field types can require another compilation.
The coarse mesh measures cost. Check resolution at the head junction
on the design of interest.

## Check stability at the applied load

Pass `orders=range(81)` to `trade.solve` or `trade.chunks` to test
the updated tangent over orders 0 through 80 at every converged design
and case. `checked_orders` records coverage. `nonpositive_orders`
lists failed Cholesky checks. `orders_positive` is true only if all
tested orders passed. An indeterminate check or missing equilibrium
leaves these columns null. The separate `positive_definite` column
always describes order zero.

The [six-land cylinder](../validation/orthogrid-cylinders.md#add-six-longitudinal-weld-lands)
uses a different search. Run `uv run --extra solver python benchmarks/numba_core.py lands48 gauges12`.
Through order 48 the frozen stability calculation on a prepared linear
state took 0.340 s warm and peaked at 496 MB. The 12-gauge series
took 4.225 s warm and peaked at 523 MB, including preparation and
the linear preload for each drawing. The 0.325 in land gave 2,693.05 kip
in both calculations. These are fixed-order predictions.

This is a check at the specified load. A tangent can lose and regain
positive definiteness on a path. Use `trade.design(i).buckling(...)`
to bracket the first observed loss from a stated preload, recover
the shape and [assess grid spacing](resolution.md).

### A converged equilibrium can miss an unstable mode

The first design in `benchmarks/assembly.py` has 2 mm heads, 1.5 mm
barrel skin and 2 mm blades. The two 1.5 m radius heads have depth
0.75 m. The barrel is 4 m long. Apply 40 kPa external pressure.
Check all orders 0 through 80 and refine the mesh with half the
elements on the barrel and a quarter on each head.

| Elements | Relative equilibrium residual | Nonpositive orders |
|---:|---:|---|
| 48 | 1.37 × 10⁻¹⁴ | None |
| 96 | 1.92 × 10⁻¹² | 0, 1, 2 |
| 160 | 3.87 × 10⁻¹² | 0, 1, 2, 3 |
| 240 | 3.71 × 10⁻¹² | 0, 1, 2, 3 |
| 320 | 2.93 × 10⁻¹² | 0, 1, 2, 3 |

The shortest solve has the smallest force residual and misses the
loss. Establish adequate resolution on limiting designs before trusting
a coarse screen over the rest of the population.

### Replay only selected candidates

Pass `candidates=[5, 0]` to `solve` or `chunks` to retain those two IDs
in the requested order. Use `refinement` to compare them across meshes.

```python
levels = trade.refinement(cases, candidates=[5, 0], probes=targets,
                          orders=range(81), factors=(1, 2, 4))
print(levels.select("candidate", "case", "elements", "ring_tip",
                    "ring_tip.change", "sign_changed", "orders_changed"))
```

Each level multiplies the original meridional element counts and keeps
the reference surfaces, supports, integration order and requested stations
fixed. `ring_tip.change` compares that probe with the preceding level for
the same candidate and case. `sign_changed` compares the positive-definite
verdict over the requested orders, or order zero alone when no scan was
requested. `orders_changed` compares the complete list of nonpositive
orders. A comparison without two resolved results is null.

When a chain or stage carries pad or sector loads, give both `solve` and
`refinement` a `loads` mapping keyed by case name. `accuracy` controls
the harmonic refinement independently at each level. An unresolved
candidate still carries its readings and retained orders. The comparison
columns stay null until both levels converge. A coupled loss involves a
group of harmonics, so the list of individually nonpositive orders and
its change are null for that check.

On a single model, `model.refine(2)` prepares the doubled mesh. Repeat
a full buckling path and check nearby competing orders on a finalist.


### Follow a stress peak when it moves

A fixed station can become unconservative when a change of gauge moves
the maximum. Mix `Peak` and `Probe` targets in the same nonlinear solve.

```python
targets = {
    "skin": ts.Peak("barrel", "von_mises", samples_per_element=6),
    "compression": ts.Peak("barrel", "axial_stress", member="stringer", criterion="min"),
    "centre": ts.Probe("barrel", "N22", u=0.5),
}
rows = trade.solve(cases, probes=targets)
print(rows.select("candidate", "case", "skin", "skin.u", "skin.side", "skin.fiber"))
```

Each peak covers one part, all meridional elements and both limits
at a node. The default `criterion="magnitude"` keeps the **signed** value
of largest magnitude. Use `"min"` for the most negative result and
`"max"` for the most positive. Specify a single fiber or omit it to
include both skin faces or both extreme fibers of each requested member.
`.u`, `.side` and where applicable `.fiber` locate that sample. An absent
feature produces a null value and location, plus a diagnostic. Queries
on the same part share one strain evaluation at each sampling density.

For one solved field, `value, station = targets["skin"].find(solution)`
gives a signed value and a fixed `Probe` that replays it. In the coupled
model the probe also retains the angle. On a part with lands, request
each region separately with `region="land"` or `region="acreage"`.
A tie selects the first sample. Check mesh and sample convergence. A
derivative evaluated with `station` holds that station fixed. Check for
near ties and switch of the controlling location before using it to size
the structure.

## Refine a shortlist

Use `progressive` on a prepared assembly or stage population. The first
level evaluates every drawing. Later levels spend the remaining budget
on pending candidates, close competitors and designs near a limit.

```python
levels = [ts.Accuracy(max_pairs=k, max_order=6*k) for k in (2, 4, 8)]
selection = population.progressive(
    service,
    levels=levels,
    probes={"rim": ts.Probe("barrel", "radial", u=0.95)},
    constraints={"rim": (-0.002, 0.002)},
)
print(selection.summary, selection.best, selection.winner)
```

Here `population` comes from `model.designs(...)` and `service` is one
case or a sequence. A pair of limits applies to every case. Use `None`
for an open side. The default objective is minimum mass. For a response
objective, set `objective` to a probe name. Minimization compares each
drawing's largest value over the cases. Maximization compares the smallest.

For a stage requirement use `population.progressive(test=test, required=-20000)`.
Supply cases as preloads. The sign follows the test direction. A chain
takes a Case as its test and a positive proportional factor as the requirement.
For actual capacity comparisons set `objective="capacity", maximize=True`.
The magnitude of a measured event fills this column. Inspect
`test_quality` before using a pending candidate’s estimate. Reaching
a stable limit leaves capacity empty. Separate cases and tests retain
their signed physical values.

- `history` holds the candidate ID, load case, level, reason for the
  solve, estimates and diagnostics. A budget counts drawings at each level.
- `summary` keeps the input order, including invalid stock, verified
  failures and pending evidence.
- `comparisons` records the signed difference from the current leading
  design and the change from the preceding matched comparison.
  `comparison_atol` is an absolute separation tolerance in objective units.
- `best` leads among verified candidates. `winner` requires a clear
  separation from every challenger that could win. When it is empty,
  `provisional` identifies the apparent leader among those with usable
  readings. A provisional candidate may have an unresolved requirement.
  Compare masses directly from the drawing and density.

Only named objectives and required constraints affect acceptance.
A wide angular search does not establish the adequacy of the meridian
mesh, wall homogenization, load sampling or design allowables.

For a capability sweep, inspect `path_evidence` in each history row.
It retains the test orders, rejected steps, samples and signed bracket
or bound at each angular level. A capacity ranking with a requirement
continues through the target and compares **both** brackets with it.
Repeating the same harmonic set under a larger limit cannot establish
that a response difference is stable.

### Decide whether the margin is large enough

Keep `rim.quality`, `rim.reason`, `rim.action`, `rim.previous` and
`rim.delta` alongside `rim`. The `rim.lower` and `rim.upper` decisions
are separate. Use names distinct from sweep columns such as `force`,
`motion` and `work`. A solver or balance failure, a new correction
warning or a stress in the rounded edge transition needs investigation.
The strict `converged` flag can remain false for a settled reading.

For a service limit, Tensyl checks the latest pair of solutions against
the absolute tolerance plus `Accuracy.output` times the largest magnitude
of the two readings and the limit. Both readings must be on the same
side. The remaining margin must exceed five times the change, including
the checks at competing peak locations and the denser reporting grid.
One verified violation rejects a drawing. Every required check must
pass before acceptance.

For example, a nominal stress moving from 9,952 to 9,992 psi against a
10,000 psi limit passes the ordinary 0.5% comparison. The 40 psi change
exceeds the remaining 8 psi margin. The decision stays pending. The
same holds for 10,048 to 10,008 psi. Conversely, 0.1 to 0.2 lbf/in can
settle a 1,000 lbf/in upper limit even though the value itself remains
an estimate.

Response rankings require a consistent governing case and feature, a
stable signed gap and genuinely wider solutions. The gap must exceed
`comparison_atol` plus five times the **sum** of the two absolute
changes. This guards against cancellation. Capacity brackets must also
be separated at their nearest edges after allowing for each bracket's
larger endpoint shift. A tie stays pending.

The factor of five is a preliminary sizing heuristic. A small change
cannot bound a shared error in both solutions. Check the meridian mesh,
competing modes and load steps on a finalist. Review local failure modes
outside the smeared shell model before selecting hardware.
