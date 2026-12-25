# Unified Fourier shells

> Design history. See the [handbook](../../index.md) for the current method and limits.

An engineer should be able to run one drawing as an isolated cylinder, connect it to a wet stage, and recover the forces on each weld and attachment. A change in how the engineer assembles the same physical test must preserve the answer.

## Implementation record

The branch starts from `ebb0e8a` and preserves the stage work. The
[handbook](../../../docs/user-guide/lands.md) describes the implemented API.
Use [patterned.yaml](../../../src/tensyl/study/examples/patterned.yaml) for a
wet stage and [lands.yaml](../../../src/tensyl/study/examples/lands.yaml) for the
six-land cylinder. These examples fix their orders to make comparisons
repeatable. The [automatic study](../../../docs/user-guide/studies.md#control-angular-accuracy)
exercises the same stage with an angular budget instead.

| Work | Implementation and checks |
|---|---|
| 1 and 9 | [NASA inputs and comparisons](../../../benchmarks/weld_lands.py) and [fixed-order records](../../../benchmarks/weld_lands.jsonl). The 42 runs at the first mesh and 12 at the second include negative results. [Installed timings](../../../docs/validation/stage.md) use separate processes for the three drawings. |
| 2 and 3 | `Shell.regions` and `Pattern.region` own the placement and section. Both preparations use `_projection.py`. See [the cross-topology checks](../../../tests/test_patterned_stage.py) and [physical cuts](../../../tests/test_lands.py). |
| 4 and 5 | Ring actions, finite pad stiffness, cavity pressure and frozen cut laws use the same Fourier coordinates as the walls. See [pad virtual work](../../../tests/test_pads.py), [pressure derivatives](../../../tests/test_stage_fluids.py) and [extraction](../../../tests/test_stage_restraint.py). |
| 6 and 7 | `accuracy.py` tests equilibrium and `_refinement.py` repeats stability searches on nested spaces. [Automatic selection](../../../tests/test_accuracy.py) and [path checks](../../../tests/test_refinement.py) preserve unresolved outcomes. |
| 8 | [Study files](../../../docs/user-guide/studies.md), [sweeps](../../../docs/user-guide/design-sweeps.md), [sensitivities](../../../docs/user-guide/sensitivity.md) and the offline inspector keep physical region identities. |

### Scope for engineering use

- A Fourier coefficient represents motion. The drawing retains the actual
  angular boundaries of the section, finite attachment or ring action.
  Applied pressures still act on the specified faces. The wall model
  retains smeared elastic properties inside each region.
- A finite search checks the supplied meridian mesh and angular window.
  Stage searches replay the path on each window. The additional force,
  motion and work probe is at the event or final tested state. The
  search can miss losses between samples or outside its order range.
  Similar eigenvalues retain a cluster warning. They do not establish
  a unique governing part or a continuous mode derivative.
- Keep the signed, nominal section stresses separate from detailed weld,
  fillet, pocket and attachment checks. The six finer landed NASA
  comparisons all retain unresolved forces. The eight-pair wet-stage
  example also reaches its limit. Neither provides a design allowable.
- Reuse occurs within a solve and for preparations with compatible drawing
  data. Coupled candidates still solve individually. A changed design
  gets a fresh angular check. No shared factorization across changed
  stiffnesses or general GPU acceleration is assumed. Stage gradients
  cover service probes at fixed orders. Vary discrete choices by replay.

The following sections preserve the original implementation sequence.

## Starting point

The inspected Tensyl checkout is `feat/stage-capability` at `ebb0e8a`. Its history includes the shell redesign and the stage work. The local `origin/main` points at `e073c05`, which predates both. Verify the remote and the working tree before branching. Keep the existing stage work intact and include it in the development baseline.

Use the checkout visible in Zed. Keep each change reviewable with its checks, handbook text and executable examples. Leave vsize independent of Tensyl’s internal solver choices.

| Current location in Tensyl | Change in responsibility |
|---|---|
| `shells/assembly.py`, `lands.py`, `topology.py` | Let the drawing own the spatial pattern, wall construction, joint law and applied loads. |
| `shells/_projection.py`, `_kernel.py`, `_junction.py`, `_pressure.py` | Use one integration of wall work and one of ring work. Preserve the physical cavity faces. |
| `shells/coupled.py`, `stage.py`, `equilibrium.py` | Prepare the same discrete equations for a part, a chain or a graph. Select numerical methods from symmetry and size. |
| `shells/enrichment.py`, `_matrix_free.py`, `cyclic.py`, `_spectrum.py` | Share convergence evidence. Keep the perturbation search independent of equilibrium symmetry. |
| `shells/_stage_path.py`, `_restraint.py`, `capability.py` | Preserve the load definition, preload, cuts and physical reaction path during refinement. |
| `shells/strength.py`, `pickup.py`, `sensitivity.py`, `_batch.py`, `_stage_sweep.py`, `study/` | Use the same physical regions, selected orders and result status in every consumer. |

## Analyst workflow

Proposed Python interface. A four-inch strip covers the whole section in its angular interval. The drawing supplies the reference radius, prepared grid and prepared flush land. Names in this sketch may change as the implementation takes shape.

```python
seams = ts.Pattern(count=6, width=4.0, angle=0.0)
barrel = ts.Shell(
    surface=ts.Cylinder(radius=107.95, length=162.0),
    section=grid,
    elements=24,
    regions=(seams.region("weld", land),),
)
```

The analyst can place that barrel in an assembly, solve equilibrium and query the two section limits along a seam. A second pattern places four sleeve pads on an existing ring. A load can use those same four arcs or just one. A controlled comparison can supply explicit Fourier orders and replay the exact mesh.

## Implementation order

### 1. Establish the reference answers

Extend `benchmarks/orthogrid_cylinders.py` and `benchmarks/weld_lands.py` using one set of drawings. Keep source data, numerical regression values and convergence checks separate. Include reference table, geometry, signs, units, supports, source revision, harmonic lists, quadrature, timing and status in each run.

Start with the existing six-land Design 1 for both rib placements, 24 meridional elements, equilibrium orders 0, 6, …, 48 and all perturbations through 48. Check the two next multiples, 54 and 60. Preserve the known imbalance as evidence. Extend to the twelve cases in the main brief and save fixed-order replays for the later automatic comparison.

**Acceptance.** Reproduce the established uniform cases and landed Design 1. Report the other landed designs even if a solver reaches its limit. Check land area, added mass and outer-face alignment by hand. Keep stage and attachment changes out of the NASA drawing.

### 2. Put the pattern on the drawing

Define a common angular placement with count, first center, physical width or angular span. Support repeated groups of adjacent regions and multiple named patterns. Track a meridional interval on the physical part. Keep the material datum, angular origin and region names through slicing, assembly, resizing and isolation.

At each meridional station, split the circle at true region edges. Handle arcs crossing zero and poles. Reject overlapping wall replacements with the names and location of the conflict. Adjacent regions may share an edge. Resolve the two sides explicitly for recovery. Add independently applied loads by superposition.

Use subintervals for quadrature at an interior axial start or end. Preserve the supplied interpolation nodes. Flag steps that could benefit from a user-placed element boundary. Distinguish a continuous circumferential band from longitudinal strips that overlap as radius decreases.

**Acceptance.** Compare circular areas and mass with hand calculations. Test wraparound, a cone, a truncated head, a terminated strip, two clocked patterns and a slice through a band. A replacement identical to the panel must preserve all results. Migrate the previous solver-owned land input and its callers together.

### 3. Assemble wall work once

Use the same shell strain and curvature measures on every part. Integrate the selected ABD, thermal resultants and areal mass over each region. Use full panel work plus the difference over replacement intervals where that reduces cost. Differentiate the same internal work for the residual and tangent.

Keep the existing kinematics for branching and offsets. Assemble them around the common wall calculation. Carry material data through to stress recovery, land load pickup, one-sided limits, member forces and thermal response. A change in dry mass must also change its inertia harmonics.

**Acceptance.** Exercise one cylinder through both current topologies with matching supports and loads. Check displacement, section resultants, tangent actions, force split, total mass and the first buckling load. Compare tangent products against central differences. Use a full angular integration as an independent check of narrow sectors.

### 4. Transfer forces through ring sectors

Represent attachment and support stiffness per unit reference ring length. Use the common ring radius for arc length and each branch’s physical eccentricity for the moment arm. Integrate the work of relative translation and rotation over the pads, including coupling between harmonics. Allow free gaps and symmetric positive semidefinite stiffness matrices.

Distinguish a load specified as a total over the active arcs from a distributed load per unit length. Declare the frame and direction. Integrate the physical footprint each time the harmonic space changes. Preserve existing uniform and harmonic ring actions. Report local tractions, projected fields and each branch reaction about a stated origin.

**Acceptance.** Check an uneven-radius sleeve with several pads against direct integration of stiffness and applied work. Exercise a coupled matrix, a continuous rigid direction, a released gap and a single loaded pad. Reintegrated force and moment must balance. Rotate the whole drawing and verify that resultants rotate and critical loads agree.

### 5. Preserve pressure, preload and cuts

Keep seals and oriented pressure faces independent of wall replacements. Apply each pressure contribution once, including thrust where specified. Preserve pressure offsets when isolating supported geometry. Check the moving liquid level and its tangent on the deformed surface. Retain pressure differences across a common dome and dry hardware inertia under signed axial acceleration.

Retain the full coupling between cut rings and Fourier orders during stiffness extraction. If more orders are needed, repeat the reduction at the same installed reference state. Never update omitted hardware along the capability path. If the reference cannot supply the larger basis, report the limitation.

**Acceptance.** Compare equal-pressure cancellation, total liquid and hardware weight, first-order response at a cut, and branch equilibrium on a three-way junction. Compare installed and isolated cases under equivalent restraints. Retain explicit reaction paths, end choices and the distinction between a tested bound and a first event.

### 6. Select equilibrium harmonics

Implement one convergence report for all paths. Test force and moment balance on unconstrained equations, motion corrections and positive reference elastic work. Apply consistent dimensionless scaling and absolute floors. Check each part and ring as well as the assembly. Keep supporting reactions separate from free residuals.

Infer symmetry from the complete physical state and the load path. Start with the smallest justified set. Probe omitted orders and higher groups, add the worst imbalances and high correction-work terms, then solve again. Verify actual changes in motion and work. A full-circle problem may need both sine and cosine at every order. Leave the meridional nodes untouched.

**Acceptance.** Match independently widened solutions for smooth, discontinuous and asymmetric cases. Test a balanced state with an unresolved omitted harmonic, a soft pad, near-zero loading and a changed unit system. Force an order or iteration limit. The report must identify the unmet check and retain the last estimate. Exact replay must recover the state.

### 7. Find the first instability

Reuse the accepted equilibrium in linear estimates, nonlinear stability, capability searches and continuation. For symmetric operators, compare independent orders or cyclic families to full-circle calculations. Choose the full coupled treatment when angular symmetry breaks. Preserve the two-sided static divergence check for nonsymmetric pressure tangents.

Test all relevant mode families while refining a load bracket. When the basis changes, re-equilibrate on a common basis and recheck the bracket and earlier intervals that could contain a lower crossing. Compare clustered modes together. Keep an estimated linear load, a verified event, a stable tested bound and an unresolved search distinct.

**Acceptance.** Recover the order-nine symmetry-breaking example and the earlier order-two dome crossing. Retain the case where a small eigenpair residual misses a lower mode. Check a continuation turn, pressure-driven static divergence and a localized instability inside a branch. Never infer local strength or a physical knockdown from a mode.

### 8. Carry results through sizing and inspection

Use the same region identities in Python, study input, command-line output, tabular sweeps, gradients and the inspector. Report the selected equilibrium and perturbation orders separately. Preserve the checks, locations, mesh, validity findings and stopping reason per candidate. Retain last estimates for inspection when a required result is unresolved.

Reuse geometry, quadrature and factorizations only when their inputs match. Use a previous design’s harmonic list as a starting guess and recheck it. Group compatible candidates. Preserve a single-design replay for every row. Differentiate on a fixed converged basis, check perturbed designs independently and flag mode switches or moving discontinuities at the observation point.

**Acceptance.** Compare each candidate in a small mixed sweep with an individual run. Check gradients of land width, offset and stiffness against finite differences away from switches. Round-trip a study with a wet stage, patterned pads and a single loaded arc. Verify that a failed constraint cannot be selected as a feasible design.

### 9. Complete the evidence and measure cost

Run the direct NASA cases and selected parameter studies described in the main plan. Use separate, explicitly supplied meshes for meridional comparisons. Repeat the stage with a six-land barrel, four pads, two cavities, a common dome and an unpressurized skirt. Validate the uniform, repeating and asymmetric calculations on the same hardware.

Record compilation cost, warm solve time, peak memory, number of retained coordinates and total time through a capability search. Compare against the baseline for the same drawing, accuracy, mesh and output. Numerical agreement comes before enabling faster paths. Document remaining costs and unresolved cases alongside improvements.

**Acceptance.** Run the affected tests and benchmark checks as each change lands. On the integrated branch run Ruff lint and formatting, type checking, the full test suite and a strict MkDocs build with the solver dependencies installed. Verify the handbook examples and keep validation-only dependencies outside the package.
