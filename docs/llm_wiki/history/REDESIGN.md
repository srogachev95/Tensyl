# Tensyl redesign

> Design history. See the [handbook](../../index.md) for the current method and limits.

23 December 2026 · Starting point `e073c0576e66e27bef3eba23f77e8fbb2628d3dc` (0.4.0)

The product is a Fourier shell solver for preliminary strength and
buckling of structures of revolution. Both analyses use the same smeared
section, the same meridian, the same loads and the same equilibrium. Recover
skin and member stresses from that state. The grid pattern describes
stiffness and real dimensions for recovery. There is no second periodic
plate solver or explicitly repeated orthogrid in the design path.

A drawing of a stiffened wall should answer three questions. How much load does
it carry for a given change in shape? Which skin bays and ribs carry that load?
How does changing one dimension move a limit elsewhere in the structure?
Build one path from the drawing to those answers. An analyst who needs only
the equivalent plate should be able to stop after the first question.

This plan supersedes the constitutive-only scope and the exclusion of JAX in
the June constitutive plan. Preserve the tested energy
homogenizer, transformation conventions, material builders, source evidence
and interchange contracts where they continue to serve the design. Replace
obsolete user workflows with their callers and examples. Keep the released
package and its published artifacts untouched during branch development.

## Tracking

Open this file in Zed beside `src/tensyl`. Each row has an acceptance test
below. A working subset stays marked partial until the rest of its scope
has evidence. Use `git log --oneline origin/main..HEAD` to review the work
in order. The public handbook describes shipped behavior on this branch.

| Work | Depends on | State |
|---|---|---|
| A. Physical wall and prepared section | Existing constitutive tests | [Analytical sections and recovery](../../../docs/user-guide/prepared-wall.md) implemented |
| B. Large design and load sweeps | A | [Orthogrid screening and load envelopes](../../../docs/user-guide/design-sweeps.md) implemented. [Nonlinear shell sweeps](../../../docs/user-guide/design-sweeps.md#solve-many-tanks-at-nonlinear-equilibrium) implemented. |
| C. Bounded shell geometry and load definitions | A | [Smooth assemblies](../../../docs/user-guide/assembly.md) implemented. [Sealed pressure and controlled axial gradient](../../../docs/user-guide/equilibrium.md#load-a-full-tank-with-a-pressure-gradient), uniform temperature and end actions implemented. [Continuous parallel pressure faces](../../../docs/user-guide/assembly.md#locate-the-pressure-surface) implemented with restrained planar cuts. |
| D. Nonlinear equilibrium and field queries | C | [Axisymmetric equilibrium and field recovery](../../../docs/user-guide/equilibrium.md) implemented. |
| E. Fourier perturbations and stability | D | [Updated equilibrium scans and mode witnesses](../../../docs/user-guide/stability.md) and [proportional linear predictions](../../../docs/user-guide/stability.md#compare-with-a-linear-buckling-prediction) implemented. [Continuation through simple folds](../../../docs/user-guide/continuation.md) implemented for both equilibrium spaces. |
| F. Strength and applicability of smearing | A, D, E | [Member stress, load split and ply faces](../../../docs/user-guide/prepared-wall.md) implemented. [Modal length scales](../../../docs/user-guide/resolution.md) implemented. [Strain variation and stress envelopes](../../../docs/user-guide/strength.md) implemented. [STAGS uniform-wall checks with both rib placements](../../../docs/validation/orthogrid-cylinders.md) implemented. [Longitudinal lands in the Fourier energy and tangent](../../../docs/user-guide/lands.md) implemented. [Signed load pickup](../../../docs/user-guide/lands.md#how-much-force-does-the-land-pick-up), separate feature envelopes and [STAGS comparisons with lands](../../../docs/validation/orthogrid-cylinders.md#add-six-longitudinal-weld-lands) implemented. Additional harmonics still expose unresolved edge forces. |
| G. Coupled harmonics and load transfer | D, E | [Direct and matrix-free coupled equilibrium](../../../docs/user-guide/coupled.md#choose-the-equilibrium-solver) implemented with angular residual diagnostics. [Matrix-free stability about a bent equilibrium](../../../docs/user-guide/coupled.md#can-the-bent-shape-buckle-at-a-shorter-wavelength) implemented. [Separate cyclic families](../../../docs/user-guide/coupled.md#separate-the-sector-phases) implemented and checked against full-circle products. Coupled pressure and ring-load paths implemented with wider-space equilibrium checks. [One-sided stretch and shear with a shared tangent plane](../../../docs/theory/shell-energy.md#tangent-plane-at-a-change-of-section) implemented. [Interior ring loads, supports and reactions](../../../docs/user-guide/coupled.md#apply-a-load-between-the-ends) implemented. |
| H. Sensitivities and design selection | B, D, E, F | [Drawing and mass derivatives](../../../docs/user-guide/sensitivity.md) implemented. [Direct and adjoint fixed-station response Jacobians](../../../docs/user-guide/sensitivity.md#differentiate-a-solved-shell) implemented for both Fourier equilibrium paths. [Isolated nonzero-order critical factor derivatives with preload](../../../docs/user-guide/sensitivity.md#critical-load-on-a-single-mode-branch) implemented. [Shared head gauges, stock selection and continuous sizing](../../../docs/user-guide/sizing.md) implemented. [Moving land boundaries and flush stock](../../../docs/user-guide/lands.md#how-does-the-response-change-when-the-land-moves) implemented. [Coupled section and meridian derivatives](../../../docs/user-guide/sensitivity.md#change-radius-at-fixed-volume) implemented with fixed-volume and moment-arm checks. |
| I. Analyst and automation workflows | Each working slice | [Joined tank walkthrough](../../../docs/getting-started/first-tank.md) and [executable README](../../../README.md) implemented. [Study files, terminal runs and JSON results](../../../docs/user-guide/studies.md) implemented. [Offline contour, inspector and mode shapes](../../../docs/user-guide/inspection.md) implemented. |
| J. Verification and performance | Every change | Local integration checks passed. See [verification and remaining limits](#local-verification-24-december-2026-utc). |

## Ownership and model limits

Tensyl owns physical wall definitions, bounded surfaces of revolution,
connections, work-conjugate loads, equilibrium, linear elastic constitutive
response, ideal instability, local recovery, resolution evidence and
sensitivities. Keep vehicle architecture, correlated flight cases, fluid
distributions, stock and tooling rules, empirical knockdowns, allowable
selection and margins in the client. A changed design can change the applied
load. Name what stays fixed when differentiating. An independent user can
install and run Tensyl without vsize or a vehicle model.

Use one consistent unit system throughout a calculation. Use SI in the
handbook walkthrough. Retain case and part identity, stations, angle, axes,
datum, pressure orientation and warnings in results. Keep the original
physical construction alongside every derived matrix. A supplied ABD
matrix is a legitimate global section with limited recovery. The solver
must never infer a pocket or local strength from that matrix.

Use small elastic material strains with finite rotations. Start from
isotropic stock and general linear sections including anisotropy, offsets
and prescribed thermal strains. No plastic redistribution, damage, fillets,
contact or cutout analysis. Keep the thin-shell and shear-deformable
assumptions explicit. Results that need unsupported physics must say so.

## A. Draw once and prepare the wall

1. Establish a physical orthogrid definition with explicit web width,
   normal pitch, skin thickness, total height, rib side and material.
   Generate the physical cell, retain member labels and state the treatment
   of crossing volume. Reject impossible layouts before analysis.
2. Let every existing cell builder use the same preparation and load-state
   API. Retain the two family and graph inputs and all named grids including
   the two bracing layouts and sandwich faces. Map a skin alone and a supplied
   linear stiffness into the same section interface.
3. Expose A, B, D, transverse shear where known, areal mass, method,
   validity, reference and capabilities. Distinguish a flat panel under
   prescribed line force from one free to bend at zero applied moment.
   Provide vectorized evaluation and component-level member recovery.
4. Test independent plate and beam limits, both rib sides, coupled
   resultants, reference shifts, thermal offsets, read-only data, missing
   geometry and the full gallery. Retain the two equal-stiffness layouts
   with unequal widest bays as a regression against loss of information.

## B. Make many designs cheaper than a Python loop

1. Accept paired arrays from optimizers and Cartesian axes for trade
   studies. Keep deterministic order, explicit broadcast semantics and
   bounded chunks. Allow a caller to retain only selected responses.
   Report candidate coordinates and reasons for invalidity.
2. Specialize the hot path only after measuring the scalar reference.
   Share the physical formulas and verify every retained coefficient,
   mass, coupling sign and response against independently prepared cells.
   Avoid repeated object creation and matrix factorizations inside a sweep.
3. Reuse prepared geometry, section bases, symbolic structure and
   load-independent work. Invalidate numerical factors on tangent changes.
   Keep caches bounded and keyed to the exact inputs that change an operator.
   Do not reuse a converged solution across incompatible constraints.
4. Measure one design, many gauges at fixed topology, a large design grid,
   many loads on one section and many nonlinear cases on one mesh. Report
   preparation, warm evaluation, throughput, memory, error, failed rows
   and build environment separately. Require a measured advantage on
   identical answers before adding native code.

## C. Specify surfaces, cuts, connections and loads

1. Represent bounded straight and curved meridians with exact first and
   second derivatives. Cover cylinders, frusta, spherical and ellipsoidal
   heads, truncations, circular transitions and ogives. Locate the physical
   pressure face separately from the analysis reference.
2. Assemble named parts with compatible end radii, tangent and explicit
   joint assumptions. Preserve one-sided quantities at section changes.
   Derive surface measures, enclosed volume, cut directions and mass from
   the same geometry used by mechanics.
3. Separate uniform controlled pressure on closed surfaces from pressure on
   a cut barrel with explicit end actions. Keep platen force, prescribed
   displacement and distributed end traction distinct. Record which load
   already includes end thrust. Separate preload and increment with case IDs.
4. Test exact sphere and cylinder integrals, pole regularity, sign reversal,
   axial equilibrium, free motion, incompatible interfaces and duplicate
   identifiers. State supported boundary conditions at the point of use.

## D. Solve the nonlinear shape first

1. Start with the axisymmetric block on a smooth meridian. Use a
   total-Lagrangian thin shell with change of metric and change of
   curvature, an elastic section and consistent external work. For uniform
   controlled pressure on a closed cavity use the variation of −pV.
   Derive the small-load solution by linearizing at zero.
2. Differentiate element energies or residuals with JAX in double precision.
   Keep the optional solver imports out of the stiffness calculator.
   Batch quadrature and elements. Reuse compiled shapes across cases and
   designs. Assemble into bands while support and coupling permit. Use
   established factorizations appropriate to definiteness and symmetry.
3. Track nonlinear residual, displacement correction, reactions, accepted
   increments and convergence. Separate a numerical failure from evidence
   of instability. Support warm starts with explicit branch and case
   semantics. Return displacement, strain, curvature, forces, moments and
   face or member responses at selected stations.
4. Verify rigid motions, membrane limits for sphere and barrel, pressure
   thrust, tangent directional differences, mesh refinement, elliptic-head
   equatorial compression and continuity of a joined vessel. Refine both
   stress peaks and integrated section forces.

## E. Resolve circumferential motion and elastic buckling

1. Use cylindrical displacement components and both Fourier phases.
   Axisymmetric stress can admit separate perturbation orders. Resolve
   order zero, order one rigid motions and higher-order pole regularity.
   Check orthotropic and extension–shear coupling before using symmetry.
2. Form the consistent second variation at the current equilibrium.
   Distinguish frozen proportional predictors from updated equilibrium
   paths. Search retained orders, preserve near ties and report coverage,
   support conditions, residuals and eigenvectors. Check a positive lower
   bracket and a negative direction at the upper bound where admissible.
3. Add continuation for limit points. Do not label a failed Newton solve a
   critical pressure. Keep incomplete order or load scans as candidates.
4. Reproduce sphere and cylindrical-shell limits with resolution checks.
   Compare two joined heads with a barrel under each pressure sign. Track
   the distinction between a barrel mode and a dome mode. Then preload
   with pressure and add axial compression.

## F. Recover feature stresses from smeared shell fields

1. Use one recovery law per physical feature across all grid patterns.
   Resolve strains and curvatures along each member, carry its signed
   offset, recover axial force, bending moment, torque and the axial
   stress distribution where the physical section is known.
2. Expose both skin faces, principal and von Mises plane stress and
   extrema with case, part, station, angle and component identity.
   Keep application allowables, local panel and crippling checks separate.
3. Report directional pitch relative to local curvature, meridional and
   hoop half waves, strain variation and changes of stiffness. Preserve
   unknown scales and unresolved cases as explicit findings. Compare
   placement-sensitive benchmarks as external verification.
4. The scope decision on 23 December supersedes the periodic plate work
   in commits 68ac6c3 through e76b1be. Those experiments remain in Git.
   Do not build a repeated-pattern solver for individual grids. If a
   controlling wave or stress field resolves individual bays, recommend
   a separate detailed analysis. Never count a short-wave smearing
   failure as a passing local strength or stability check.

## G. Coupled Fourier response and load transfer

1. Reconstruct angular fields, evaluate nonlinear kinematics at angular
   quadrature points and project work back onto the harmonics. Refine
   quadrature separately from Fourier order. Azimuthal loading and
   nonuniform prestress can couple orders even on a surface of revolution.
2. Model changing reference sections, ring restraints and cut forces
   within the smeared Fourier formulation. Retain one-sided quantities,
   physical end work and checks for load transfer, including bending,
   shear and torsion. Symmetry reduction must retain both phases and
   admit symmetry-breaking perturbations.
3. Benchmark against Thornburgh and Hilburger, NASA/TM-2010-216876,
   sections 2, 5 and 6. Vary rib placement and end bands independently on
   Design 1, both rib sides. Keep the separate Hilburger 2018 Table 4
   cylinder distinct. Establish resolution recommendations from comparisons
   of pitch to curvature, response variation and mode wavelengths. Never
   transfer a knockdown between definitions without separate evidence.

## H. Sensitivity and optimizer interface

1. At regular equilibrium solve Kᵀ z = J_q and report J_x − R_xᵀ z for
   a scalar response. Use tangent solves when there are few input
   directions. Include section preparation, loads and changing geometry
   when those inputs vary. Compare with complete re-solves over several
   step sizes and meshes.
2. For isolated critical modes include preload sensitivity. Track clusters,
   mode switching and limit points separately. Treat stock selection,
   integer counts and topology as discrete. Benchmark a reproducible
   sizing study with the same loads, constraints and final rechecks.
3. An optimizer should be able to work in arrays with stable IDs, request
   diagnostics only for rejected designs and reproduce the controlling
   state as a single analysis. Re-evaluate finalists against refined models.

## I. Make the engineering workflow inspectable

Keep import time and dependency count small. Make the everyday Python
path discoverable with typed parameters, compact summaries, actionable
errors and examples under test. Give scripts and agents a versioned,
machine-readable input and output path with explicit units, capabilities,
case identities and failure details. Support batch input without a server,
safe configuration parsing, documented schemas and deterministic results.
Provide a local example from drawing through recovery and a runnable
design trade. Check the wheel in an isolated environment with and without
optional numerical dependencies.

## J. Evidence and delivery

Treat the following as separate questions. Did the equations solve?
Did the discretization and search resolve the response of interest?
Does the model apply to the drawing? Only the application can decide
whether a design satisfies its allowables.

Use local, reviewable commits with tests and handbook updates for each
slice. Run focused checks while developing. At integration run Ruff lint
and format, ty, pytest, strict MkDocs, local link and anchor checks, and
package smoke tests. Record numerical anchors and negative cases. Do not
publish packages, deploy documentation or tag a release during this work.

### Local verification, 24 December 2026 UTC

Source tree `src/tensyl` at `03e45cb` is identical to the one tested at
`a918500`. This is a development build. The package version remains 0.4.0.
Use the checkout to run the [first tank](../../../docs/getting-started/first-tank.md)
and the [sizing study](../../../docs/user-guide/sizing.md).

- Python 3.12.13, Apple M5 Pro. With the locked solver, 729 tests passed.
  Without the optional solver, 520 passed and 49 skipped. Ruff lint,
  format, ty, strict MkDocs and local link and anchor checks passed.
  Remote CI and other platforms remain unverified.
- The source distribution and wheel passed Twine. Installed wheel checks
  covered base imports, section reports, nonlinear equilibrium, the order
  5 vacuum bracket and offline reports. With NumPy 2.3.5, SciPy 1.15.0,
  JAX 0.8.0 and Polars 1.30.0, 63 focused tests passed with runtime
  warnings promoted to errors. See [installation](../../../docs/getting-started/installation.md)
  for the earlier Apple Silicon warning.
- [Assembly benchmark](../../../benchmarks/assembly.py) measured 450 warm design
  and load pairs per second at 160 elements, or 115 with sign checks
  for orders 0 through 80. These checks evaluate the specified load.
  Critical load searches require further solves. The 48-element screen
  missed negative directions present on refined meshes.
- Review the [STAGS comparisons](../../../docs/validation/orthogrid-cylinders.md)
  and the [pressure comparison](../../../docs/validation/pressurized-cylinder.md)
  before adopting a model. The six-land demonstration retains an unresolved
  wider-order residual. Drawing 290 flags a nearby mode and drawing 274
  still flags the joint strain gradient. None establishes local capacity.

### Starting references

- [Existing formulation and conventions](../../../docs/theory/tangent-plane-homogenization.md)
- [Ciarlet and Mardare, An Introduction to Shell Theory, pp. 44–46](https://www.ljll.fr/~mardare/recherche/pdf/introshells.pdf#page=44)
- [NASA nonlinear shell formulation](https://ntrs.nasa.gov/citations/19720015267)
- [Thornburgh and Hilburger, NASA/TM-2010-216876](https://ntrs.nasa.gov/citations/20110004012)
- [Hilburger, AIAA 2018-1697](https://doi.org/10.2514/6.2018-1697)
- [JAX implicit differentiation](https://docs.jax.dev/en/latest/_autosummary/jax.lax.custom_root.html)
