# Share a study

A reviewer needs the physical drawing, pressure direction, supports and
search range to reproduce a buckling result. A table of equivalent stiffnesses
alone loses most of that information. Keep the questions beside the drawing in
one local YAML or JSON file. The same file can contain several load cases and
studies of nearby designs.

For independent arc ties, holes, mapped temperatures or branches from a saved
state, start with [the v2 surface drawing](drawings.md). This page describes
the original v1 Fourier studies. Both formats use the same file reader.

```python
from tensyl import study

source = study.example("tank")
spec = study.parse(source)
bound = study.prepare(spec)
print(bound.base.free_dofs, bound.base.assembly.mass)
print(bound.sections["grid"].B)
print(study.Study.model_json_schema()["properties"].keys())
```

The supplied `tank` is the [joined tank](../getting-started/first-tank.md).
Its `service` job asks for stresses and two sensitivities at fill pressure.
`vacuum` searches the external pressure path. `gauges` runs three thicknesses.
Use `study.example("bend")` for the two-phase Fourier solution and
`study.example("section")` for stiffnesses alone. The latter works with
the base install. Install the solver extra for shell analyses.

## What goes in the file

`study.read(path)` reads a single `.yaml`, `.yml` or `.json` file.
`study.parse(text, syntax="json")` takes strict JSON, and `study.parse(mapping)`
accepts data you already have in Python. Put `format: tensyl.study/v1`,
an `id` and `units` on every study. Use `SI` for m, N, kg and K, or `in-lbf`
for in, lbf, lbm and °F differences. Density is mass per volume for this
static model. Supply angles in radians. Convert all values **before** writing
the file. Labels never rescale a number.

- Name `materials` and `walls`. A `skin` takes thickness and optional [offset](prepared-wall.md#keep-a-plate-face-flush-at-a-thickness-step). An `orthogrid`
  takes its side, skin thickness, overall height and two sets of blade
  dimensions. A `kind: section` wall stores a canonical cell or plate
  stiffness in the study units. Older `kind: artifact` walls that embed
  [version 3 records](external-workflows.md) remain readable. Any
  length, force, mass and temperature labels there must agree with
  the study units.
- List `parts` from start to end. Each gives a name, surface, wall name,
  element count and optional mesh grading. The surface kinds are
  `cylinder`, `head`, `cone`, `sphere`, `cap` and `arc`.
  [Geometry and joints](assembly.md) have the same checks as in Python.
- Declare a support for every open cut, including a free one. Omit poles.
  `{at: [aft, barrel], edge: {radial: true}}` holds the radial displacement
  of an entire joint ring. Positive pressure acts outward. Use `caps: true`
  for the [pressure thrust at cuts](equilibrium.md). For a sealed tank
  the signed `pressure_gradient` acts per length along x. See the
  [full tank study](equilibrium.md#load-a-full-tank-with-a-pressure-gradient).
- Name `cases` and `probes`. For an applied moment, lateral force, torque
  or ring load, optionally prescribe `harmonics`. These are the retained equilibrium
  orders. A stability search can use a wider range. `{through: 80}` means
  every order from zero through 80. For the coupled problem use [both
  phases](coupled.md) and check the wider-space equilibrium error.
- Name `jobs`. A `solve` refers to one case. A `buckling` job scales an
  increment at fixed optional preload. A `sweep` varies named wall
  dimensions on a fixed axisymmetric assembly. `paired` broadcasts lengths
  of one across the other axes. `product` varies the last listed dimension
  fastest. Preserve mapping order when exchanging candidate IDs.

Coupled `solve` and `buckling` jobs accept
[`solver: krylov`](coupled.md#choose-the-equilibrium-solver) for large
angular expansions. The default is `direct`. A nonlinear Krylov solve
records a null `equilibrium_positive` and the number of tangent `products`.

The reader rejects duplicate keys, unknown fields and YAML aliases. Quote
names such as `"on"` and `"off"` that YAML would otherwise interpret as
Booleans. The schema describes shape and types. Preparation also checks
references against actual walls, support locations and probe capabilities.
Only analysis can establish convergence. Use trusted study sizes. Reading a
file never invokes user code or follows a model reference, but the requested
mesh, Fourier orders and design population all consume local resources.

## Control angular accuracy

Omit `harmonics` on a chain or `stage.orders` on a stage for automatic
equilibrium. Try `tensyl example patterned` for a two-tank stage with six
seams, four pads and a single loaded arc. Remove its fixed `stage.orders`
and edit the service job to set a resource limit. This drawing breaks all sector
symmetries and can be expensive with enrichment. Start with the six-land
case in [stage validation](../validation/stage.md#timing-and-replay) for a smaller example.

```yaml
jobs:
  service:
    kind: service
    case: ascent
    accuracy: {max_order: 24, max_pairs: 8, guard: 2, enrichment: auto, output: 0.005}
    absolute: {hoop: 1.0}
```

`solve`, `service`, `sweep`, `trace`, `buckling` and `capability` jobs
accept the same optional `accuracy` mapping. A solve or service job can also set an absolute tolerance for
each named probe. Here the allowable change in hoop force per unit
length includes 1 N/m in addition to the relative tolerance. For
fixed orders put the enrichment choice in the harmonics or stage
block. Explicit orders default to ordinary Fourier.

The other accuracy keys are `min_pairs`, `force`,
`motion`, `work` and `stability`. Leave the perturbation orders out of
a buckling or capability search to use the automatic comparison. A chain
can also keep fixed equilibrium harmonics for that comparison. Always
inspect the retained orders, the wider check and the job status.
An `order_limit` gives a partial result. Replay a fixed drawing before
interpreting local peaks at a seam. A service job can request probe
derivatives by naming dimensions in `wrt`.

Both chains and stages record the normalized drawing digest in
`input_sha256`. The assembly records the Python source digest in
`source_sha256` and the local Git commit in `revision` when available.
A wheel can report a null revision. Compare both hashes when checking
a replay. The commit alone cannot identify uncommitted changes.

## Track the governing location

Use `u` for a single reading or `criterion` for a search. For example
these three probes can share the same barrel calculation.

```yaml
probes:
  hoop: {part: barrel, quantity: N22, u: 0.5}
  compression: {part: barrel, quantity: axial_stress, member: stringer, criterion: min}
  skin: {part: barrel, quantity: von_mises, criterion: max, samples_per_element: 6}
```

`min` and `max` compare signed values. `magnitude` returns the signed
reading with the largest absolute value. A stress search tests both
extreme fibers unless you select `fiber`. For an `axial_stress` peak,
omit `member` to search every member in that section. The winning index
appears in `peak_locations`, or `<name>.member` in a sweep. A fixed
`axial_stress` probe requires a specific member and fiber.
A part with longitudinal lands
needs `region: land` or `region: acreage`. Set `angles` on the search
to refine the angular sampling of a coupled solution. The maximum is a
sampled value. Check convergence in the mesh and the sampling separately.

The `solve` result includes `peak_locations`. Replay a result by passing
the saved fields into `ts.Probe`. The tank study includes `stringer_peak`
and `skin_peak`.

```python
import tensyl as ts
from tensyl import study

run = study.run(study.parse(study.example("tank")), jobs="service")
job = run.report["jobs"]["service"]
point = ts.Probe(**job["peak_locations"]["stringer_peak"])
print(point, point(run.objects["service"]))
```

With `wrt`, Tensyl differentiates the selected reading at that **fixed**
station, angle, element side and fiber. A tie or a change in governing
location can make the envelope nonsmooth. Review the active location
after each design change. Sweep rows keep the location in
`<name>.u`, `<name>.side` and, for stresses, `<name>.fiber`. Path
tables also keep `<name>.theta`, and every refined turn has its own
`peak_locations`.

## Solve the study and keep the evidence

```python
from tensyl import study

spec = study.parse(study.example("tank"))
run = study.run(spec)
print(run.report["status"])
for name, job in run.report["jobs"].items():
    print(name, job["status"], job.get("error"))
fill = run.objects["service"]
print(fill.at("barrel", u=0.5).membrane_force)
rows = run.objects["gauges"]
print(rows.select("candidate", "mass", "tip", "diagnostic"))
```

Use `study.validate(spec)` for a description without a solve, or
`study.run(spec, jobs=["service", "gauges"])` to narrow the work. Supply a
prepared study to reuse its mesh. When changing the drawing, edit the input
and prepare it again. The result keeps the original solution, buckling
search or Polars table for every job that reached that point.

`run.json()` writes `tensyl.result/v1`. It includes the normalized `input`,
its SHA-256 over `spec.model_dump_json().encode("utf-8")`, the package
version, units, matrices, capabilities, section warnings and model size.
Use `study.parse(report["input"])` to replay the input. The digest describes
the calculation requested. Store the source revision with any engineering
record made from a development checkout.

Read `status` first. `computed` means the requested calculations ran.
`partial` retains completed results when a later request such as a
derivative failed. `error` gives a failure without a usable result.
A `validated` record stops at preparation. Missing numerical entries are
`null`. Every result still needs engineering review.

- A solve includes residual, probes, reactions, joint mismatch and strain
  variation. `equilibrium_positive` applies to the retained equilibrium
  coordinates. Request `stability` to test the specified trial orders.
  A positive coupled work ratio needs checks for both the Ritz residual
  and the extra equilibrium residual in that wider space.
- A buckling job reports `search` separately. Read the samples, rejected
  steps, bracket, mode work and spacing checks. `no_loss_sampled` gives no
  critical factor. An unresolved coupled check withholds its factor.
  With `mode_shapes: true`, `nodes` gives axial position and radius.
  Each axisymmetric mode gives real and imaginary displacement components
  in axial, radial, positive azimuth order. Multiply by exp(i n θ) and take
  the real part. A coupled upper check gives a real array indexed by node,
  component and Fourier coefficient, constant followed by cosine and sine
  for each positive order. Scaling and phase are arbitrary.
- For an axisymmetric `buckling` job include zero and set
  `relative_gap: 0.05` to look for [competing modes](stability.md#check-for-a-change-of-governing-order)
  up to 5% beyond the first upper factor. The extra searches use the
  same `intervals` and `rtol`. Each `competitors` entry includes its own
  bracket, trial orders, samples and resolution checks. The inspector
  shows each additional mode as **Competing**. Check for a first
  bracket before interpreting an empty list.
- A sweep keeps invalid drawings as rows with a diagnostic. Inspect
  `valid`, `converged`, `diagnostic` and any requested order scan per row.
  Use [Python chunks](design-sweeps.md) for large studies. The report
  collects the full result table.

In `bend` the midspan compressive skin stress changes by about 37 Pa out
of 22.4 MPa as the highest equilibrium order rises from four to six. At
order six the wider-space residual is about 5.75 × 10⁻⁷. Keeping that same
state, the smallest work ratio changes from 0.71216 at trial order eight to
0.69775 at 20. The dominant order changes from six to seven. Extending to
60 gives the same ratio to ten decimal places on this 32-element mesh.
Check equilibrium order, search range and meridional mesh independently.

## Use the terminal or pipe the result

From a development checkout use `uv run --extra solver tensyl` in place of
`tensyl` below, or activate the synced environment. `python -m tensyl`
accepts the same arguments.

```bash
tensyl doctor
tensyl example tank > tank.yaml
tensyl validate tank.yaml --format text
tensyl run tank.yaml --job service --job vacuum --format text
tensyl run tank.yaml --format json > tank.result.json
tensyl schema > study.schema.json
```

The text summary orients a reviewer. The JSON record carries the full
findings. The default is text at a terminal and JSON for a pipe. Omit a
filename or use `-` to read standard input. `tensyl example bend --json`
prints the normalized model with default values filled in.

For independent inputs, pass a file of newline-delimited JSON records to
`tensyl batch designs.jsonl`. The process emits one JSON object for each
nonempty line, flushes it and continues after a bad record. `line` is
one-based, including blank lines in the count. `id` is available once
the study parses. Invalid fields have a path and reason. A partial or
failed job returns process status one after the remaining jobs and lines.
Use a sweep within a study when designs share geometry.

## Save one design

After screening a population, select a candidate by its original ID.
The selected input has one independent nonlinear solve for each case in
the sweep. The probes, mesh, steps, Newton tolerance and stability orders
come with it. The command prepares the chosen drawing without running
the population. It writes any selection error to standard error.

```bash
tensyl select tank.yaml --sweep gauges --candidate 2 > candidate.yaml
tensyl run candidate.yaml --html candidate.html --format text
```

The Python equivalent is `study.prepare(spec).candidate("gauges", 2)`.
IDs start at zero, before filtering or sorting. Selecting a candidate
does not imply that it passed any screen. If two parts now have different
dimensions, each gets its own wall even if both shared the original gauge.

A design built directly in Python can also become a study. Here the aft head
gets a thicker skin. Capture the changed drawing and a fresh pressure path.

```python
from pathlib import Path
from tensyl import study

tank = study.prepare(study.parse(study.example("tank")))
changed = tank.base.resize({"aft.thickness": 0.0035})
drawing = study.capture(
    changed, id="heavier aft head", units="SI",
    cases=tank.cases.values(), probes=tank.probes,
    jobs={
        "fill": {"kind": "solve", "case": "fill", "strength": True},
        "vacuum": {"kind": "buckling", "increment": "external",
                   "orders": {"through": 100}, "tolerance": 1e-8},
    },
)
Path("changed.yaml").write_text(drawing.yaml(), encoding="utf-8")
```

Pass a Fourier model and `loads={"bend": [moment, shear]}` to preserve
ring actions by case name. With no `jobs` argument each case gets an
equilibrium solve. `capture` assigns names to equal materials and walls
and keeps part and case names. It preserves the prepared drawing,
restraints, quadrature and load definitions. It cannot save the optimizer,
a Python callback, an initial guess or the path
taken to reach that drawing. Always supply the units used in Python.

### Carry a custom grid into a study

Use `study.capture` for a single prepared wall as well as for a full
vessel. A section study needs no mesh, case or solver installation.

```python
import tensyl as ts
from tensyl import study

metal = ts.IsotropicMaterial(E=70e9, nu=0.3, density=2700.0)
wall = ts.prepare(ts.Skin.laminate([ts.Ply(metal, 0.002)], offset=0.001))
saved = study.capture(wall, id="barrel skin", units="SI")
replayed = study.prepare(study.parse(saved.yaml())).sections["wall1"]
assert replayed.layers == wall.layers
```

Capture stores the physical dimensions for a skin or orthogrid. A
custom cell or laminate goes into a `section` wall under the same
study format. The optional `layers`, `profiles` and `thermal` next to
`data` retain the physical inputs for recovery. A bare external workflow
artifact carries only the mechanical information encoded there.
A cell with known beam stiffness can give member forces while still
lacking the profile needed for stress.

Each layer includes its material, thickness, inward coordinate, angle
in radians and label. Profiles follow the cell's member order. A null
entry means the profile is unknown. The [same recovery checks](prepared-wall.md)
verify that integrated layers reproduce A, B and D and that EA and EIy
give the same modulus on a supplied homogeneous profile. Thermal forces
and moments refer to one temperature increment in the section axes.
If the constituent expansions determine these loads independently,
the supplied values must agree. The `context` on a wall carries optional
validity scales, with `flat` for an infinite minimum radius. A dimensional
sweep keeps the explicitly supplied scales when you select a design.
Review them if the intended wavelength or pitch changes.

## Follow a load transfer or a turning point

Use `tensyl example lands > lands.yaml` to reproduce the coarse
[Design 1 comparison](../validation/orthogrid-cylinders.md#add-six-longitudinal-weld-lands).
The wall in `parts` describes the acreage. `regions` on each part maps a name
to a **replacement** wall, count, optional angular origin and either
`width` along the reference arc or `span` in radians. This changes both
mass and stiffness. Every wall uses the same reference surface. The
example includes the signed offset that keeps the outer faces flush.

Each `solve` can request the following checks.

- `pickup: {wall: [0.25, 0.5, 0.75]}` returns the signed integrals, arc
  means and their ratio. Use `region: land` or `region: acreage` on a
  probe to read one side of an edge. The default at an edge is the land.
- `stability: {through: 48}` with `cyclic: true` tests every order from
  zero to 48. The six identical sectors give four distinct
  [families](coupled.md) of perturbations. Each row of `stability.families`
  reports the phase between neighboring sectors, orders, lowest tangent
  work ratio and dominant order. Compare all four. The first loss can
  break the symmetry of the loading. A `buckling` or `trace` job can also
  set `cyclic: true` when it specifies `orders` on a repeated model.
- `check_orders` tests force balance outside the retained equilibrium
  space. Include higher multiples of the symmetry order. Compare
  `equilibrium_check.residual` with the solve residual. Read
  `equilibrium_check.resolved` before using any prediction. The example
  passes within the trial space but fails the separate check at orders
  54 and 60. `equilibrium_tolerance` defaults to 10⁻⁵ and applies to each
  check separately. Raising it cannot improve the solution.
- For `geometry: linear`, `linear_buckling: {through: 48}` scales the
  [frozen stress field](stability.md#compare-with-a-linear-buckling-prediction).
  Its factor belongs to this particular trial space. Refine both equilibrium
  and perturbation orders. The six-land example still has unresolved
  boundary forces.

Use `tensyl example cap > cap.yaml` for [continuation](continuation.md).
A `trace` job takes an increment and an optional fixed preload. The
ordered `points` include probe readings. `turns` contains refined extrema
of the load on that branch. `termination` explains why tracing stopped.
Supply `orders` including zero for `loss`, the first sampled instability
and its pair of equilibrium states. An earlier nonaxisymmetric loss can
govern. In Python, `run.objects[name]` holds the path or solved field and
`run.checks[name]` holds the corresponding path loss or linear prediction.

### Read partial results

Run `uv run --locked --extra solver tensyl run benchmarks/six-lands.yaml --format text`
from the repository. The nonlinear service job and the fixed linear
prediction use the same inward orthogrid drawing. A partial job preserves
the last valid readings. In this example the strict motion check keeps
the job partial and the CLI returns exit code 1. The land and bay line
forces and the nominal stringer stress at midspan still settle. The
inward fiber's most compressive sample lies in the edge transition and
remains an estimate. The text summary and HTML inspector show angular
quality by quantity. In JSON inspect `convergence.history[-1].outputs`
and the rows in `strength`. The prior field used to compute changes stays
in Python. Exports contain the resulting comparisons.

A linear prediction with a single prestress field remains an estimate.
In automatic capability jobs, compare `test_estimate` or `tested_bound`
with `test_quality`, `test_reason` and `test_action`. Use `requirement`
for the signed decision. See the [stage example](stage.md#verify-a-minimum-pressure)
for an isolated dome under an additional external pressure.
