# Enriched Fourier shells and convergence

> Design history. See the [handbook](../../index.md) for the current method and limits.

Tensyl should help an engineer choose a lighter structure without letting an unresolved weld edge reverse the design trend. The same drawing should support preliminary strength and buckling checks from a single component through a fluid-loaded stage.

## In scope

- **Enrich automatically at known discontinuities.** Use changes in wall properties, connection stiffness and applied loads to place extra functions at physical edges. A uniform shell under smooth loading keeps the ordinary Fourier basis.

- **Allow manual overrides.** Analysts can switch off enrichment or fix it for comparison and replay. Record the actual basis used for each result, including the edges and functions added.

- Use the same representation for linear and nonlinear equilibrium, strength recovery, linear buckling, nonlinear stability, continuation and capability searches.

- Apply common angular convergence checks across those analyses. Carry the evidence into studies, design sweeps and optimization. Keep the meridional mesh under the analyst’s control.

- **Judge each engineering quantity independently.** First require the shared equilibrium checks to pass. Keep resolved outputs usable when another output is still changing. Mark unresolved estimates clearly. An optimizer may accept a design only when the objective and every active or required constraint have resolved.

- **Refine large sweeps progressively.** Screen candidates with enriched elements, then refine promising designs and those near a constraint. Retain every candidate and its evidence. An unresolved estimate can guide the next solve but cannot by itself eliminate a design or establish feasibility.

- **Track absolute values and relative performance.** Refine competing designs together. A stable difference may guide the search. Require absolute convergence of the objective and each required constraint for final sizing. Leave the ranking unresolved if the comparison cannot distinguish the designs.

- **Stop automatically when the requirement is verified.** A minimum load or pressure check may end once the full path through the target passes the required checks. Continue toward first instability within the analysis limits when the user needs actual capability, reserve factor, a capacity derivative or a capacity ranking.

- Test design trends as well as individual loads. Preserve the six-land cylinder comparison and the unresolved outward-rib discrepancy.

## Why it matters

In the inward-rib example, increasing the land thickness from 0.20 to 0.40 in changed the predicted linear buckling load by −149 kip at Fourier order 48. The enriched prototype and a separate polynomial discretization both predicted about +149 kip. Both use the same shell mechanics. This compares angular approximations. Nonlinear behavior still needs independent checks.

## How to use a partially resolved result

Suppose the barrel’s critical load settles and passes its mode checks while the peak bending moment at a seam keeps changing. A study that needs only buckling capacity can use the critical load. A study that limits this moment must refine the result or flag the candidate as unresolved.

## Progressive refinement in a design sweep

Start with a quick estimate for each drawing. Record the basis, load path, required outputs and reason for any further work. Prioritize candidates near the best objective or a constraint. A failed solve or a depleted refinement budget leaves a visible unresolved candidate.

Before accepting a design, check every quantity used by its objective and constraints. If an unresolved candidate could improve the result, distinguish the best verified candidate from the optimum of the full sweep.

### Comparing close designs

Compare the same quantity at matching refinement levels under the same physical test. Track the signed difference between the designs and the change in that difference. Keep the individual predictions and their convergence histories alongside it.

The existing six-land study provides a close comparison. For 0.300 and 0.325 in lands, ordinary Fourier at order 48 favored the thinner land by 18.25 kip. At order 96 the difference was just 0.26 kip in favor of the thicker one. Enriched order 96 and a separate polynomial discretization both favored the thicker land by about 20.5 kip. Preserve the reversal as a regression case. Observed changes are numerical evidence and cannot bound every source of error.

## Proposed workflow

Use the same six-land drawing for an isolated barrel and a connected stage. Tensyl locates the seam edges before the first solve. Keep the basis fixed along each nonlinear load path. Use it for equilibrium, force recovery and the tangent that tests buckling. Allow perturbations that break the symmetry of the applied load.

For a resolution check, expand the basis and repeat the search from the same preload. Compare the first loss of stability, the competing modes and the change in each requested output. An explicit override can reproduce the ordinary Fourier calculation without changing the drawing.

### What a sweep row means

Keep each result tied to the load case, preload, test direction and state where it was measured. Report a verified test limit separately from a critical load, a linear prediction and an unresolved search. Never rank two critical loads from tested limits alone.

For a mass sweep with a 2,500 kip compression requirement, an adequate stability check through 2,500 kip can settle that constraint. Leave the critical load empty. If the first loss is clearly below the target, report a failed constraint. If the instability bracket straddles the target, refine it or return an unresolved result.

Apply the same rule to a negative differential pressure test. Measure progress along the specified direction from the fixed preload. Keep the signed pressure, cavity definitions, exposed ends and reaction path in the result.

## Proposed verification

- Check rotation of the drawing, changes in the integration rule and a wider range of harmonics. A 0.44° rotation changed the previous force diagnostic from 1.51% to 1.07% with no change in shortening or land pickup.

- Check the buckling shapes separately from equilibrium. Compare all four independent phase families for six lands with a full circumference calculation. Verify that the larger space actually adds shapes to each relevant family.

- Check that a bonded seam stays connected and shares a common shell normal under finite rotation. Include curved shells, changing radius, strip ends and fluid pressure.

## Implementation

Start with the six-land comparison and check that the solution can represent the deformation at the interface. Then carry the same basis through the nonlinear tangent, pressure and connections. Add quantity checks and progressive sweeps on top of that shared calculation. Finish with the examples, performance measurements and regression tests.

Keep the existing unified solver work on the feature branch. Use small commits with tests and handbook changes in each.

An analyst should be able to draw a barrel once, check the required load, then use the same model to find its first instability. This proposal covers the full Tensyl workflow. The linear experiment supports the choice of angular approximation. Finite rotation and pressure still need verification.

## What the analyst will see

Keep the existing drawing, section, load and restraint inputs. Let `Accuracy` govern refinement. Add automatic enrichment, plain Fourier and fixed enrichment to the same solver. A fixed harmonic cutoff alone must not imply that an output passed refinement.

Proposed Python usage with a prepared stage and an analyst-defined test. The test defines the pressure or force direction, reaction path and maximum search extent. The names below illustrate the API contract.

```python
accuracy = ts.Accuracy(enrichment="auto")
check = stage.capability(test, preload=service, accuracy=accuracy,
                         required=target)
capacity = stage.capability(test, preload=service, accuracy=accuracy)
```

`check` may stop after it verifies the target. Return the signed tested bound and the status of the constraint. `capacity` seeks the first loss up to the supplied search limit. If it reaches that limit without a loss, return only the tested bound. Only a resolved instability provides a critical load. An explicit request for later continuation keeps that work in the search.

Keep numeric outputs easy to use. Attach a table of checks keyed by candidate, case, state, quantity and location. Each row carries the estimate, its units or scale, the previous estimate, change, tolerance, status, reason and a reference to the basis and test history. Keep measured values for unresolved results. An untested output is unchecked until it has evidence.

## Implementation sequence and evidence

Start from `daee39a` on `feat/enriched-fourier`. The unified solver, its drawing format and its existing manual comparisons are the baseline. Keep numerical changes in Tensyl and the application independent of solver internals. Write the approved plan into the repository before editing the solver. Each step below ends in a reviewable change with tests and documentation.

### 1. Lock down the failures that can reverse a design choice

Extend `benchmarks/weld_lands.py` and the shell tests. Save the six gauge comparison, input drawing, physical units, support conditions, rib side, mesh, cutoff, quadrature and solver revision. Record the plain Fourier results even when they fail the current checks. Keep the separate polynomial angular calculation as a verification reference outside the production solver.

Reproduce Design 1 at 24 meridional elements, zero pressure and six 4 in lands. Compare inward 0.200, 0.325 and 0.400 in results with about 2,585.1, 2,692.7 and 2,734.3 kip from the refined angular patches. Include the 0.300 versus 0.325 in reversal. Run the full gauge series under matched refinement. Compare the load pickup and moment transfer separately.

Keep the nominal outward discrepancy visible. The refined model gives about 3,905 kip against the published smeared result of 4,077 kip. Compare corresponding drawings and report model differences separately from numerical variation. The NASA comparisons are computed results, not hardware tests. See [Thornburgh and Hilburger, NASA/TM-2010-216876, Tables 2.1 and 6.2](https://ntrs.nasa.gov/citations/20110004012).

**Acceptance.** The fixed plain calculation reproduces the prior numerical behavior. A nominal load match by itself cannot pass the trend tests. Derive regression tolerances from reference refinement and solver residuals before testing the enriched implementation.

### 2. Give each physical edge a compatible set of functions

Introduce one description of the angular basis in `shells` shared by `_harmonics.py`, `_projection.py`, `coupled.py` and `stage.py`. Collect edges from the actual geometry, connection laws, preload and increment. Merge coincident locations while retaining their physical owners. Use the ordinary Fourier path for uniform cases. Keep explicit wave numbers distinct from added interface amplitudes.

Start with the periodic functions from the linear experiment. Remove their projection onto retained waves. Scale the remaining functions and test their independence. Keep edge functions in every admissible phase family. Provide evaluation, projection, physical derivatives, field transfer between levels, and a record that can recreate each basis. Reproject the field when the enrichment changes.

**Early mechanics check.** A bonded edge needs common displacement and a common deformed normal. Test how to permit in-plane strain and curvature jumps without a hinge under finite rotation. The cylinder’s linear component restrictions alone do not establish that property. If they fail, enforce compatibility in the edge frame and include its derivatives in the tangent before extending the basis.

**Acceptance.** Verify constant motion, rigid rotation, periodic wraparound, adjacent edges, no material contrast, very narrow lands and a rotated copy of the same model. Check field transfer, virtual work and conditioning under refinement. Report rank loss or unsupported geometry explicitly.

### 3. Integrate the basis into the shell equations and recovery

Preserve each region’s smeared ABD, offsets, mass and thermal resultants. Split angular work at physical cuts. Integrate both the background and the replacements with rules appropriate to the added functions. Differentiate the same energy for equilibrium, tangent actions and prestress. Update `_action.py`, `_matrix_free.py`, `_krylov.py` and `prestress.py` so direct and iterative solves represent the same work.

On a cone or head, the edge angle of a fixed-width strip changes with radius. Include the resulting meridional and mixed derivatives. Test strip ends inside elements, poles and transitions between parts. Preserve the physical side of a cut in strain, stress, pickup, member and probe recovery. Check transferred forces and moments in a common frame. The axial load parallel to an axial seam is free to differ on its two sides.

**Acceptance.** Reproduce the reference trends from step 1. Compare the two sides of straight unloaded seams and compare integrated force and moment balance under loaded interfaces. Check direct against matrix-free products, derivatives of work against finite differences, and quadrature changes at fixed basis. Match an isolated shell with the same shell prepared as a stage.

### 4. Carry the same motion through joints, cavities and isolation

Update `_joint.py`, `_junction.py`, `_pressure.py`, `_face.py`, `_restraint.py` and stage assembly. Replace assumptions about equally weighted Fourier samples wherever the new integration rule or basis changes projection. Use the same physical motion for pad slip, distributed loads, reactions, pressure area, volume and liquid level.

Keep the installed boundary response frozen at its specified extraction state. When changing the angular basis, rebuild the installed reference at the same preload and condense it again. Preserve any affine force offset and interactions across cuts.

**Acceptance.** Exercise a sleeved joint with multiple pads, an offset ring, a three-way junction and an isolated component. Verify integrated pad work against recovered distributions. Compare equal common-dome pressures, signed acceleration, frozen and updated partial fill, and an unpressurized skirt with independent balance and derivative checks.

### 5. Resolve nonlinear buckling and continuation

Use the enriched perturbation space in `cyclic.py`, `_spectrum.py`, `_coupled_path.py`, `_stage_path.py`, `continuation.py` and `path_stability.py`. Hold a compatible basis fixed along a replay. Re-equilibrate the preload and path when the basis grows. Test perturbations that break load symmetry. For six identical sectors check all four independent phase families against a full circumference solve.

Search for the first loss, including a limit point or an earlier symmetry-breaking mode. Check preload, accepted path states and both sides of the bracket. Recheck competing modes after subdivisions. Test the upper witness in the lower tangent using a common space. Refine load steps independently near close modes, turns and changes of branch. Retain failures and rejected steps.

**Acceptance.** Recover the ordinary Fourier benchmarks with the override. Include the outward order-nine loss that sixfold equilibrium alone would miss. For enriched cases compare against a separately refined angular discretization along the nonlinear path, including one pressure case. Check that continuation beyond a turn cannot replace the first event. If a cluster prevents identifying a unique mode, report that uncertainty independently of the load.

### 6. Give each quantity its own convergence evidence

Build on `accuracy.py` and `_refinement.py`. Require a valid physical state, successful equilibrium, restraint compatibility and force and moment balance. Keep the Newton residual distinct from imbalance in added functions. Combine sine and cosine phases before comparing harmonic amplitudes. Keep large individual residuals visible with the affected location, phase family and test range.

Use correction work, motion and changes between solutions. Measure the work needed to correct the free residual with a positive constrained reference stiffness. Include the energy of the new functions and their coupling. Treat the result as a refinement indicator. It cannot bound buckling error near a loss of stiffness. Handle unloaded and near-zero outputs with physical absolute scales.

Grow every relevant phase family. A larger cutoff that adds no functions to a governing family cannot count as an independent comparison. Use a wider check beyond the retained harmonics and refine integration separately. For stability, also test the mode equation in a larger space, the load bracket and changes in the lowest competing modes.

**Acceptance.** Reproduce the rotated-force discrepancy and the narrow testing window from the investigation. Require invariant decisions under rotation and unit changes. Include cases in which a load settles while a seam stress changes, a small static residual hides a bad mode, and the solver runs out of budget. Calibrate thresholds against refined comparisons before switching the automatic defaults. Keep spatial mesh and physical applicability findings separate.

### 7. Stop at a verified requirement when the query permits it

Use the existing `Capability` distinction between `bound`, `critical`, `prediction` and `bracket` in both chain and stage workflows. Interpret a target as progress along the specified signed increment at fixed preload. Reject an inconsistent direction or a target beyond the analyst’s search limit. Preserve the reaction path, exposed ends and pressure convention.

Stop the search at the target only if all required path, stability, angular and output checks pass. Recheck the route to the target on each required level. If a loss lies clearly below it, the constraint fails. If a bracket overlaps the threshold, refine it or keep the constraint unresolved. An unstable preload, failed equilibrium or unverified gap cannot be a pass.

**Acceptance.** Compare early and full searches for a compression requirement and negative differential pressure, with and without preload. Exercise a target below the loss, one above it, an overlapping bracket and a budget limit. Require the same constraint decision on the same physical test. A successful early exit has no critical load, critical mode, reserve factor or critical-load derivative.

### 8. Refine and rank large design sweeps

Extend `designs.py`, `_batch.py`, `_stage_sweep.py` and study capture. Keep the original candidate ID, input order and all cases. Save the achieved basis, evaluation level, reason for further work, rejected steps and per-quantity evidence. Separate invalid geometry, pending evidence, verified failure and verified feasibility. Preserve candidates with missing probes or unresolved searches.

Promote promising designs, close competitors and candidates near a constraint. Refine a pair under comparable conditions and check the signed performance difference. Require consistent load definitions and outcomes. A change in the governing branch warrants another comparison. Without enough separation, leave the ranking open. Stop with a provisional shortlist if a pending candidate could change the winner.

Key cached values and derivatives by drawing, load, basis, output and active feature. Include derivatives of moving boundaries and basis functions where applicable. Compare sensitivity results with direct replays. Withhold an ambiguous derivative when a mode or active feature changes. A resolved value remains available independently.

**Acceptance.** Check the 0.300 and 0.325 in pair against an illustrative 2,680 kip requirement. Require consistent decisions after reordering, chunking and replay. Test a promising unresolved candidate, a sensitivity at a mode exchange, and a sweep where a tested bound suffices for feasibility but cannot rank capacities.

### 9. Verify the installed workflows and computational cost

Carry the same defaults, overrides, achieved basis and evidence through Python, YAML, CLI, reports and the inspector. Update the handbook and sizing example. Give an analyst one short workflow for a barrel and one for a pressure-loaded stage. Check that exported results reconstruct edge motion and retain unresolved flags.

Measure wall time, peak memory, degrees of freedom, tangent products and path evaluations at matched output accuracy. Separate first compilation from warm runs. Compare the uniform fast path, the landed cylinder, the patterned wet stage and an optimizer sweep. Reuse geometry and quadrature when compatible. Never reuse a factorization after the tangent changes.

**Acceptance.** Keep quick analytic and invariance tests in the main suite. Run the full NASA matrix and harder nonlinear comparisons separately with the source revision, inputs, tolerances, timing and unresolved outcomes. Run Ruff, formatting, type checks, pytest and a strict MkDocs build. Document outstanding differences and the limits of preliminary sizing.

## What this establishes

The results describe a smeared, linearly elastic shell on the supplied meridional mesh and tested load path. Report actual angular resolution, model limitations and empirical knockdowns separately. A refined angular approximation alone cannot establish weld-toe stress, discrete rib failure, imperfection sensitivity or hardware qualification.

## Implementation and verification record

The implementation lives in Tensyl. The sections above are the original
design and acceptance targets. The links below describe the delivered
behavior and the comparisons that can be reproduced.

| Area | Implementation and verification |
| --- | --- |
| Drawing, angular work and field recovery | [Bonded edges](../../../docs/user-guide/lands.md#resolve-a-bonded-edge), [basis, cone integration, work and phase tests](../../../tests/test_edge_space.py) |
| Coupled stages, pressure and installed restraints | [Stage guide](../../../docs/user-guide/stage.md), [pressure, pad and mode tests](../../../tests/test_enriched_path.py), [repeated extraction](../../../tests/test_refinement.py) |
| Convergence and signed requirements | [Per-reading evidence](../../../docs/user-guide/lands.md#decide-which-readings-have-settled), [independent motion and width checks](../../../tests/test_output_resolution.py), [path comparisons](../../../docs/validation/orthogrid-cylinders.md#independent-nonlinear-checks) |
| Candidate decisions | [Progressive sweeps](../../../docs/user-guide/design-sweeps.md), [budget, tie, repeated basis and bracket cases](../../../tests/test_progressive.py) |
| Study files and benchmarks | [Study controls](../../../docs/user-guide/studies.md#control-angular-accuracy), [land gauges and the NASA matrix](../../../docs/validation/orthogrid-cylinders.md#bonded-edge-functions-on-the-same-meridian), [stage replay](../../../docs/validation/stage.md#timing-and-replay) |

### Boundaries of the evidence

* The displacement space enforces a continuous slope, with a localized
  quadratic transition for paired edges. It excludes a hinge. The
  in-plane strain transition occupies a small angular interval. A
  point reading there can remain unusable even with a stable load.
* On varying radii the displacement functions use fixed angular stations
  at the strip ends and midpoint. The work integral follows the physical
  cuts. This avoids differentiating a moving displacement basis and
  maintains exact derivatives of the chosen field. Check the motion on
  rapidly changing profiles separately. The frustum test establishes
  area and harmonic work, without establishing accuracy for every taper.
* The stability comparisons cover finite angular windows and sampled
  load paths. A sign change between samples can be missed. Angular
  indicators, mode residuals and drift do not bound error in load,
  local stress or reserve factor. A close cluster can leave the mode
  ambiguous. Recheck the meridian mesh and physical assumptions.
* The saved cylinder matrix reports fixed-space estimates. The separate
  polynomial reference supports the inward gauge trend. The nominal
  outward difference and failed motion checks remain open. The
  nonlinear cylinder is a comparison across angular representations
  with the same shell mechanics. None of these results is a hardware
  qualification or a calibrated imperfection knockdown.
