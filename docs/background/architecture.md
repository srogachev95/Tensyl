# Follow one shell solve

Start at the [tank example](../getting-started/first-tank.md). The drawing
specifies the wall datum, section, meridian, connections and boundary data.
A solve keeps those inputs separate from the mesh and from the computed state.

## Where to look

```text
materials, geometry, wall layers
              ↓
        Wall or Section
              ↓
shells/drawing     parts, lands, supports, rings, cavities and loads
       element     interpolation, kinematics and energy density
       system      coordinates, constraints, pressure work and tangents
       solve       direct, batched and Krylov corrections
       results     station values, strength, spacing and probes
       analysis    load paths, stability, refinement, sizing and gradients
              ↓
     study, inspection, files and adapters
```

The arrows follow the data. Source dependencies go back up the page.
The public assembly starts preparation on demand so that wall calculations
can run without importing Numba, SciPy or Polars.

1. **Draw the wall.** `Wall` integrates its strips for stiffness,
   mass and recovery operators at one datum. See [axes and reference
   surface](../theory/conventions.md) before changing an offset.
2. **Prepare the mesh.** `assembly.prepare(...)` evaluates the exact meridian
   and stores interpolation and quadrature data. Adjacent tangent spans can
   share coordinates. A connection with slip, offsets or several branches
   needs an explicit map between ring and span motion.
3. **Balance the case.** Element derivatives give internal forces and
   stiffness. The system adds pressure work and ring actions, then restricts
   the balance equations to admissible motion. A direct or iterative solve
   gives a correction. Check the [equilibrium criteria](../user-guide/equilibrium.md)
   before interpreting reactions. Fixing a free rigid coordinate cannot
   supply an external reaction.
4. **Read the state.** `state.at(...)` locates the element and interpolates
   its displacement before evaluating strain. At an interface, select the
   part and the side of the station explicitly.
5. **Test stability.** A [buckling search](../user-guide/stability.md)
   repeats equilibrium along a path and tests more circumferential orders.
   Keep a tested bound, a bracketed loss and an unresolved search separate.

## What the analyses share

`shells/model.py` and `shells/solution.py` present the same calls for
a shared node or an explicit ring. The Newton loop in `solve/newton.py`
compares dimensionless force and motion errors. The band and ring systems
supply the constrained equations and the linear correction. The ring
system also checks a backtracking step against a fixed residual norm.

`solve/continuation.py` corrects an arc predictor in its original plane.
The banded solver can use two right-hand sides and falls back to a pivoted
border at a fold. Explicit ring equations retain the full sparse border.
The common loss bisection in `analysis/loss.py` accepts signed evaluations
in either load or arc coordinates. Each path controls its own load steps
and retries. A rejected solve supplies no sign.

`analysis/refine.py` compares successive angular windows. A search
supplies its solve and comparison functions. A prescribed window and an
adaptive equilibrium check use different rules for choosing the next
orders. Both keep the last successful result and one evidence record
per accepted level. A failed enlargement supplies no new comparison. An
unresolved preload can withhold a critical factor even when two
successive mode calculations agree.

The element force and tangent in `element/energy.py` are the first
two derivatives of the same shell potential. The solver compiles them
for real or complex fields. In a plain design sweep, one Numba worker
retains the bands for one design and load case through equilibrium and
the order scan. In a landed sweep, the workers share assembly of the
current design. The cyclic solver checks every requested family and
discards its factor before starting another. An oversized band falls
back to tangent products. See [the storage limits](../user-guide/coupled.md).

The dependency checks in `tests/test_shell_architecture.py` include imports
inside functions. Runtime imports must respect the layer order and remain
acyclic. A module or function with a leading underscore belongs to its
own layer. The other layers use shared names such as
`element.energy.hessian` and `system.fourier.restriction`.
Keep imports at the top of the module. Defer a solver import only where
a base installation must work without Numba, SciPy or Polars.
Applications should use the [public API](../api/shells.md).
A separate check limits each shell function to a McCabe complexity of 15.

<a id="planned-fourier-and-wavelet-refinement"></a>

## Fourier plus local polynomials

The aim is to keep the same analysis when a smooth tank acquires a weld
land, a pad or a change in stiffness. The [six-land experiment](../validation/wavelet-lands.md#how-far-into-the-panel)
favors a Fourier series with compact polynomials on the land and a
short distance into each adjoining panel. The experimental
[cylinder calculation](../validation/wavelet-lands.md#check-the-common-solver)
uses `system/compact.py` for these intervals. Wavelets remain a separate
experiment. Only a faster checked result on a partial land or a local
buckle would justify reconsidering them.
`system/angular.py` evaluates and records the field. The equilibrium
and phase searches share the same slope restrictions in
`system/families.py`. For the symmetric compression test,
`system/reflection.py` checks the section, load, polynomial supports and preload
before reducing a conjugate pair. The periodic and alternating phases
retain both parities. Smooth calculations keep the existing harmonics.

The [polynomial prototype](../validation/hp.md) asks how far the same
assembly can go with just the mean and a partition of the circumference.
`benchmarks/hp/field.py` supplies the angular columns to the projection
and constraints in `analysis/coupled.py`. Equilibrium, continuation, tangent
work and strength recovery still follow the paths above. The trial selector
lives with the experiment. It has no public solver switch.

For the sharp linear cylinder the elastic preload and phase searches
share angular products of the value, slope and curvature. At a fixed
angular rule with zero pressure, `element/harmonics.py` evaluates
the geometric work of six unit section actions once per meridian
station. The gradient for each unit action supplies the corresponding
row of the linear strain operator. This gives the prestress, including
the thermal offset, without differentiating the field a second time.
Weighting the six matrices by the frozen resultants reproduces
the point Hessian because that work is linear in the resultants.
Pressure and moving edges keep the point calculation. The pressure
surface and the end work still belong to the original energy and loads.

The cylinder experiment in `analysis/cluster.py` uses the same
constrained bands to count crossings at a prescribed load.
`solve/inertia.py` counts negative directions by block elimination.
`solve/spectrum.py` compares that count with an independent mode
search and checks each mode in the original elastic metric.

`analysis/linear_check.py` compares equilibrated angular and meridian
meshes under axial compression. It retains the attempted meshes,
individual phase shifts and probe changes. It withholds the multiplier
if either comparison runs out of work or loses a bound. An in-memory
restart retains the same drawing, increment, fit and probes. It stores
the measured values and phase bounds independently of the displayed
history. A tighter tolerance rechecks those values before requesting
new solves. A smaller total budget also counts the reused trials.
Replay takes the saved level, angular orders and fit and repeats that
solve directly on the supplied drawing. The caller must supply the
original case and probes to reproduce the same readings. The intervals
and degrees are prescribed for these tests. For a sharp cylinder,
`section=(part, u)` also tests pickup and signed axial force balance.
With `auto_order=True` the third proposed cutoff goes first. Only after
two successful lengthwise changes do the two lower orders need solving
on the last two meshes. A missed angular check then calls for the next
order on the same three meshes. Each mesh and order counts against the
solve limit. The history is chronological. Read `comparison.accepted`
for the finest accepted calculation. It remains `None` until all six
comparisons pass, even if the last solve returned a bounded multiplier.
The order and memory limits still apply. In `analysis/linear_guard.py`
a cheaper trial can be checked without extracting a new spectrum. The
load needs a positive lower shift in every family and an admissible
upper witness after rebalancing. The benchmark repeats that test in two
larger polynomial fields on the same meridian.
Automatic selection in the library, finite rotation of the sharp bond
and moving releases remain open.

The plan in `benchmarks/wavelet/PLAN.md` starts with a check that a
repeated sector and the full shell do the same work on a taper. It then
tests the load, mode shape, reactions and section readings independently.
On the most concentrated cylinder mode, refining along the length moved
the first load by 65 kip after the angular comparison looked good.
Both directions need a check.

The plan leaves the current [study formats](../user-guide/drawings.md)
in place. Each intact drawing moves to the shared calculation only after
its loads, connections and history have been reproduced. The v2 input rejects
cutouts and interrupted welds. The installed Fourier solver still
uses its [existing edge functions](../user-guide/lands.md#resolve-a-bonded-edge).
