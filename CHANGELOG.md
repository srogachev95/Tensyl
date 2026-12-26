# Changelog

All notable user-facing changes to Tensyl are recorded here.

Tensyl follows pre-1.0 semantic versioning: public APIs may still change between
minor versions, while patch releases should stay backward compatible except for
bug fixes that correct clearly wrong behavior.

## Unreleased

- The next minor version replaces cells, homogenizers and plate builders
  with `Wall` and `Section`. See the [0.4 migration table](docs/migration.md)
  for the published names and version 4 files. Version 2 and 3 stiffness
  and result files import as sections.
- Honeycomb now separates the faces and carries shear without adding
  the in-plane stiffness of straight ribs. The density estimate includes
  doubled ribbon walls. [Check the core mass](docs/migration.md#honeycomb-mass)
  when replacing an old member drawing. Transverse shear comes from
  equilibrium in each wall direction. Abaqus export requires both values.
  Shell buckling omits shear deformation and flags shear-sensitive modes.
- Retired the standalone validation library and its campaign runners.
  The formula checks remain in the test suite. Previous numerical
  evidence remains in the repository archive.

- Pass a scalar `Wall` or `Section` as `wall=` on a shell or land.
  Use `model.with_walls` to keep the meridian and replace its walls.
  `model.sweep` accepts a drawing with dimension arrays or a sequence
  of sections per part. Stress probes follow the chosen sheet or rib
  even when resizing moves its face.

- Supply dimension arrays to evaluate a population. Pick flat row indices
  with `wall.take(ids)` before requesting large matrices. Invalid rows have
  a diagnostic and NaN results. Scalar slopes hold all other layer dimensions
  fixed. For a skin change at fixed stock height subtract the web height slope.

- Call `wall.solve` with a line force and either a moment or a curvature.
  `sheet_stress()` and `rib_stress()` report the inner and outer fibers of
  each strip. Sum `load_split()` over strips to check force and moment balance.

- Draw sheets and straight ribs from the inside face outward with
  `tensyl.wall.Wall`. The datum bisects the contiguous skin unless you
  choose the inner face, the stack midpoint or the outer face.
- All grids count metal at a crossing once. For the reference drawings
  in `tests/data/wall_reference.json`, mass per area falls by 0.40% for
  the isogrid, 0.68% and 0.37% for double and single bracing, 0.39% for
  the diamond, 0.31% each for the triangular and Kagome grids, 1.45%
  for crossed tees and 0.14% for the orthogrid sandwich. The machined
  orthogrid already used this rule. With three or more directions the
  product of open fractions estimates the area left between ribs.

- The shell solver uses Numba, SciPy and Polars. JAX is needed only
  for the independent test calculations. Allow for compilation on
  the first solve and keep the compiled cache between runs.
- Check the lowest work ratio by factoring each cyclic family where
  its bands fit in memory. Read the mode residual and the equilibrium
  error alongside the bound. A mode carried entirely by land edges
  has no dominant ordinary Fourier order.
- Correct angular integration and transfer of the equilibrium on
  tapered shells with fixed edge enrichment. Recheck earlier results
  for these shells. The sign, critical order and load can be affected.

- Set a partial stage fill with `Fill(level=..., density=..., ullage_pressure=...)`.
  The level is an axial station fixed throughout the analysis. Remove
  `fill_control` from Python and study cases and replace `mass`, `volume`
  or `fraction` on each fill with the chosen station. The reported
  liquid mass can change with deformation. Use prescribed pressure for
  gas alone or for a completely full cavity.

- Solve each design and load case through its stability check on one
  Numba worker. The plain shell sweep now returns up to 1,024 rows per
  chunk by default, up from 32. Use `size` to limit table memory.
  The last chunk contains only requested rows.
- Use the same `Model`, `Case` and `Solution` for joined shells and
  named rings. Read [analysis outcomes](docs/api/shells.md#analysis-outcomes)
  before treating a pressure bound as a critical load.
- Fix false instability and thrust reactions on free closed vessels.
  Scale the explicit ring equations for mesh refinement.
- Prepare a ply stack with `Skin.laminate` and save a single prepared
  wall with `study.capture`. Existing version 3 files remain readable.
- Find cell builders, beam profiles and stiffness types under `cells`,
  `sections` and `core`. Explicit imports from `tensyl` still work
  for these names. Wildcard imports now select the drawing and analysis API.
- **Breaking changes from 0.4.0** include the removal of `tensyl.fields`,
  `point_at`, `Surface`, `SurfacePoint`, `FlatPlate` and `Ellipsoid`.
  Provide the cylinder length and use a [fraction along the meridian](docs/user-guide/geometry.md#moving-from-040).
  The version 3 reader returns stored grid samples without an interpolator.
- Retire `Homogenizer`, `HyperelasticModel`, `tensyl.verification`,
  the `rve` and `direct_ec` result sources and constructor arguments
  for fixed engineering component order. Set the reference surface on
  `StrainConvention`. Old source names survive in imported diagnostics.

- Put named wall regions on a shell with `Pattern.region` and
  `Shell.regions`. Use `with_regions` to revise a prepared chain.
  This replaces the development-only `fourier(lands=...)` argument.
- Apply finite attachments and ring actions over one arc or repeated
  arcs. Recover pad tractions and integrated forces and moments.
- Choose harmonics automatically for angular equilibrium and stability
  searches. Inspect force, displacement and work checks and replay a
  prescribed basis through Python or a study file.
- Run the wet `patterned` example and the [NASA weld-land comparisons](docs/validation/orthogrid-cylinders.md).
- Assemble branched Fourier shells at named rings, with elastic attachments
  and per-branch forces, moments and relative motion around each ring.
- Load multiple propellant cavities with signed acceleration, hydrostatic
  head, controlled gas pressure and optional dry hardware inertia.
- Test an entire stage or selected hardware with explicit or extracted
  supports. Track the first sampled instability, a static divergence or a
  tested bound, with optional continuation and linear prediction.
- Run the common-dome and sleeve studies from Python or the CLI. Compare
  section populations, replay selected designs and inspect the
  [verification evidence](docs/validation/stage.md).

## 0.4.0 - 2026-09-29

This release adds thermal loads, laminated rib sections, load recovery, design
sweeps, and portable model artifacts. The engineering handbook now follows one
SI panel example and includes generated section and pattern drawings.

### Updating from 0.3.1

- Replace `DirectECHomogenizer` with `stiffener_family_cell(...)` and
  `EnergyHomogenizer().compute(cell)`.
- Remove `include_in_plane_bending` arguments. The member model now uses
  Nemeth's first approximation, `chi_Z = 0`, throughout.
- Set `core_axial_eccentricity` when the sandwich reference differs from the
  core midplane, and account for rib mass in the corrected `areal_mass` result.
- Update downstream artifact readers for schema v3 output. Tensyl still reads
  v2 stiffness and homogenization-result files.

### Changes

- Preserve the recorded Tensyl version when loading a saved stiffness atlas.
  New sampling records the current version; the file producer still identifies
  the writer. This fixes cross-version schema v3 round trips.

- Redraw the section figures from builder geometry with clear dimension symbols
  and computed centroids. Correct the tee web-height definition and add the
  skin-closed hat's median shear-flow path. Add executable examples and 15
  pattern figures covering every named grid, both bracing options, regular
  variants, and all sandwich cores. Use node-centered orthogrid repeat views.

- Refresh the README, glossary, source references, and verification narrative;
  document the retained CalculiX skin ABD6 comparison and correct the FEM
  evidence overview. Convert field-map examples to SI, reuse executable examples
  in documentation tests, and check public documentation links in CI.

- Introduce an engineering handbook with a connected SI panel walkthrough,
  executable source snippets, checked output tables, and diagrams of the
  repeat cell, reference surface, and plate deformation modes.
- Reorganize the mechanics and practical guides around materials, rib sections,
  repeat patterns, and result workflows. Add executable SI examples for thermal
  loads, laminated walls, hat torsion, transformations, sweeps, and shell fields;
  retain existing documentation URLs and move file-format details into reference.

- Write external-workflow schema v3 with canonical cell, sampled atlas, and
  thermal-resultant artifacts. Readers retain v2 stiffness/result support;
  new writers always emit v3. Atlas loading validates built-in surfaces,
  grids, sample frames, and recorded sample digests.

- Add explicit material/member thermal expansion and separate uniform-temperature
  laminate and cell thermal resultants, with frame rotation, reference shifts,
  and clear refusals for missing expansion data.

- Add deterministic parameter sweeps with named coefficients, complete mass,
  warning codes, and parameter context on failures.

- Add membrane-equivalent laminated wall sections with stiffness-weighted
  centroids, and optional single-cell Bredt torsion for a hat closed by an
  isotropic skin. Couplings that the beam model cannot retain are refused.
- Add `tensyl.adapters.abaqus_shell_general_section` for full ABD and transverse
  shear keyword output, with surface density and explicit checks for unsupported
  shear laws and missing Abaqus/Explicit mass.
- Add `ABDStiffness.strains` to solve coupled generalized loads, with a clear
  error for singular stiffness. Add `member_loads` and `MemberLoads` for affine
  first-approximation rib forces, bending moments, and torques, with documented
  signs and per-member scaling.
- Add `check_cell_geometry` to compare the drawn periodic length density with
  the member density used by homogenization, accounting for shared boundaries
  and overlapping pieces. Unlabeled graph members now retain their edge's
  family name, falling back to `"member"` when both are omitted.
- Add `ConstantStiffnessField.orientation_rad`, measured counterclockwise
  from surface e1 to stiffness e1 about +n. Fields now support a constant
  material angle relative to each sampled surface frame.
- Give `ABDStiffness` a compact representation and add `summary()` strings on
  stiffnesses and homogenization results, with labeled engineering blocks,
  optional unit labels, warnings, and result assumptions.
- Add `Ply.from_degrees` and `layup` for degree-based laminate inputs, paired
  angles, repeated plies/groups, and symmetric stacks in explicit bottom-to-top
  order. Unsupported notation raises `ValueError`.
- Add `ABDStiffness.from_published_blocks` for explicitly importing matrices
  rounded to printed precision. It checks each block's relative asymmetry,
  averages qualifying entries, and records the corrections. Strict symmetry
  failures now raise the public `StiffnessSymmetryError`.
- Infer missing validity pitch from the longest cell repeat vector or largest
  family spacing while preserving caller-supplied scales. Add
  `ValidityContext.from_surface_point` for local curvature context. Reports
  distinguish unavailable checks from exceeded thresholds, and assumptions now
  state that cell-scale deformation relaxation is not solved.
- Base the membrane-bending coupling warning on `B_residual`, measured in
  Mandel components after the best common reference shift. Rotating the axes
  or moving the reference surface no longer changes this indicator. Keep
  `B_fro` for the report's original surface and axes, and report the
  least-squares `neutral_surface_offset` in homogenization diagnostics.
- Compare `ABDStiffness`, `HomogenizationResult`, `SurfacePoint`, and
  `FlatPlate` by value. Equal stiffnesses now work as dictionary keys instead
  of raising NumPy's array truth-value error, and signed zeros no longer split
  the hashes of equal values.
- Keep the attached validity report when rotating an `ABDStiffness`; rotation
  used to drop it silently.
- Reject `Ellipsoid` polar angles outside `(0, pi)`. Those angles used to return
  an inward normal, which silently reversed every eccentricity sign.
- Count stiffener mass in homogenized `areal_mass`. `BeamSection` gains an
  optional `mass_per_length`, thin-wall sections fill it from material
  density, and a result now reports `areal_mass=None` with an assumption when
  the skin or any member has no mass data. It used to report the skin's mass
  alone, which understated a stiffened panel.
- Add `core_axial_eccentricity` to the sandwich core cells. The core used to be
  pinned to the reference surface, which is right only when that surface is the
  core midplane; any other choice of face shifts gave the wrong `D` block.
- Remove the `include_in_plane_bending` option from members, stiffener
  families, and every cell constructor. It let a member's `EIz` resist plate
  curvature across the member, which beam theory does not support; Nemeth's
  first approximation, `chi_Z = 0`, is now the only model. `EIz` and `EIyz`
  stay on `BeamSection` as section data.
- Rebuild the SP-8007 reconciliation without that extension. Every
  coefficient in every case now agrees with the corrected SP-8007 formulas to
  roundoff, so the report drops the low-`EIz` cases, the in-plane inertia
  sweep, and the bending-ratio plot.
- Replace `DirectECHomogenizer` with `stiffener_family_cell`, which turns
  `StiffenerFamily` inputs into a cell for `EnergyHomogenizer`. The direct path
  ran the same strain map through the same assembly, so it was never an
  independent check; the tests now compare family stiffnesses with the
  classical smeared-stiffener terms written out by hand.
- Drop the `symmetric` and `energy_consistent` diagnostics. Both were always
  `True` by construction, so they looked like checks without being any.
- Move `ValidityContext`, `ValidityThresholds`, and `ValidityReport` into
  `tensyl.core.validity`, with `validity_report_for_stiffness` in
  `tensyl.core.validity_checks` (all still exported from `tensyl` and
  `tensyl.homogenizers`), and type `ABDStiffness.validity` as
  `ValidityReport | None`. Anything else now raises `TypeError`.
- Remove the unused `LinearModel` protocol and the `ConstitutiveModel` alias;
  `HyperelasticModel` remains the stored-energy contract.
- Add `Frame2D.is_close` and use it wherever frames must agree: superposition,
  cells, fields, and atlases. Frames that differ only by label or by rotation
  roundoff are now compatible; exact `==` still backs hashing.
- Test Python 3.13 and 3.14 in CI alongside 3.12, and list them in the package
  classifiers.

## 0.3.1 - 2026-07-28

- Project roundoff-level assembled tangents onto Tensyl's symmetric
  ABD-plus-transverse-shear form while rejecting material block asymmetry and
  unsupported coupling through a typed `HomogenizationNumericalError`.
- Make tangent rank, positive-semidefinite diagnostics, and orthotropic
  reduction warnings relative to stiffness scale so floating-point
  interpretation remains stable across practical unit scales.
- Route rotated ABD stiffnesses through the same canonical tangent boundary,
  preventing large valid coupling blocks from failing fixed absolute symmetry
  checks.

## 0.3.0 - 2026-07-22

- Correct thin-wall section properties by treating each segment as a rotated
  rectangular strip and combining centroidal inertia with the parallel-axis
  theorem.
- Rename named-cell inputs around local-frame families and coordinate spans:
  `e1`, `e2`, `positive_diagonal`, `negative_diagonal`, `e1_pitch`, and
  `e2_pitch` replace ambiguous stringer/rib and family-spacing names.
- Add `diamond_cell` for Nemeth's figure-15 pattern.
- Retain plot-agnostic nodes, member-family edges, repeat vectors, and optional
  boundaries on every named cell through `CanonicalUnitCell.geometry` and
  `CellGeometry.segments()`; node coordinates are named `e1` and `e2`.
- Support separate extension-weighted `axial_eccentricity` and shear-weighted
  `shear_eccentricity` inputs, defaulting the latter to the former.
- Correct the eccentric in-plane shear sign so positive shear eccentricity
  produces positive `B66` coupling under the documented `+n` convention.
- Make Nemeth's `chi_Z = 0` assumption the default; retaining member `EIz` and
  `EIyz` is now an explicit `include_in_plane_bending=True` extension.
- Replace the circular Nemeth comparator with independent scalar `A`, `B`, `D`,
  and `As` assembly from basic-cell tables 4-9, and document the roundoff-level
  verification results.
- Add Google-style docstrings across the public API with concise input, output,
  and failure contracts.

## 0.2.1 - 2026-06-30

- Tighten public README and documentation prose, including solver handoff,
  homogenization, validity, conventions, and example pages.
- Fix documentation consistency around Tensyl's current equivalent-stiffness
  terminology and coefficient handoff wording.

## 0.2.0 - 2026-06-30

- Add `ABDStiffnessCoefficients` and `ABDStiffness.coefficients` so direct
  equation workflows can read named `A`, `B`, `D`, and `As` terms without
  indexing matrices.
- Add `orthotropic_coefficients()` for aligned orthotropic shell handoffs,
  including the modified twisting coefficient `Dbar_xy = 2*D12 + 4*D66` and
  warnings when off-axis terms are present.
- Add an SP-8007 reconciliation report, validation harness, and public artifacts
  comparing Tensyl orthogrid/isogrid stiffnesses with SP-8007 elastic constants,
  including the corrected isogrid `EA z^2` terms and torsion-constant
  sensitivity plots.
- Add Nemeth grid-cell validation comparators for the committed validation
  cases.
- Remove root-level compatibility modules such as `tensyl.constitutive`,
  `tensyl.laminates`, `tensyl.rotations`, `tensyl.conventions`, and
  `tensyl.typing`; import from `tensyl` or the focused subpackages instead.

## 0.1.0 - 2026-06-29

Initial public PyPI release.

- Package `tensyl` for Python 3.12 and later.
- Provide core ABD stiffness models, strain/resultant conventions, rotations,
  materials, laminates, sections, tangent-plane cells, homogenizers, geometry
  surfaces, stiffness fields, and solver-neutral YAML/JSON I/O.
- Include validation fixtures and formal MkDocs documentation for mechanics
  assumptions, units, examples, and external-workflow handoff.
- Publish under the MIT license.
