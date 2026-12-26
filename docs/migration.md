# Moving from 0.4

A wall now owns the drawing and its calculated properties. Start with
[one skin and two families](user-guide/prepared-wall.md), read
`wall.abd` or pass the wall to a shell. To enter a measured matrix
use `Section`. Check units, axis 1 and the positive normal before
comparing the old and new results.

## Results that change

- Crossings contribute mass once. The [walkthrough](getting-started/first-homogenized-cell.md)
  now gives 7.632 kg/m². A machined orthogrid already used this rule.
  Three or more directions use an overlap estimate.
- A honeycomb core supplies shear stiffness and spacing. It carries no
  in-plane load. The earlier equivalent straight ribs overestimated
  both extension and bending. Recheck the mass when changing from a
  member drawing to a [regular expanded core](#honeycomb-mass).
- Two directional shear values come from [wave equilibrium](theory/wall.md).
  They cannot represent arbitrary cross coupling. The shell still
  omits shear deformation. Review a sandwich buckle accordingly.

### Honeycomb mass

The old hexagonal cell took the sections and construction dimensions
of individual members. `Core.honeycomb` takes the cell size across
flats and the thickness of **one** foil. It includes a second foil
along the ribbon. If you know the manufactured density, use it with
the measured shear moduli in [`Core`](user-guide/cores.md).

For example, the `honeycomb` case in `tests/data/wall_reference.json`
has two 0.03 in faces and a 1 in core. The metal density is 0.1 lbm/in³.
For a cell size of 0.125 in and foil thickness of 0.002 in, the
[expanded-core estimate](theory/wall.md#estimating-honeycomb-properties)
gives a panel mass of 0.01027 lbm/in². The old member drawing gave
0.00800 lbm/in². Those drawings contain different amounts of foil.
The change is separate from the crossing allowance for straight ribs.

## Files

The [file reader](api/file-format.md) converts version 2 and 3 stiffnesses
and homogenization results to supplied sections. Use Tensyl 0.4 to
open old cells and atlases and export the required stiffnesses. The
separate thermal artifact is retired. The JSON, YAML and mapping
functions in `tensyl.io` now write version 4 and accept one scalar wall
or section. `SCHEMA_VERSION` is 4. The schema name and `SchemaError`
remain available.

## Public names in 0.4

| Imported name | Current use |
| --- | --- |
| `ABDAtlas` | Removed |
| `ABDStiffness` | Section(abd, shear=...) |
| `ABDStiffnessCoefficients` | Read A, B and D directly |
| `BeamMember` | Rib(width, pitch, angle=...) |
| `BeamSection` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `CanonicalUnitCell` | Wall with sheet, grid and core layers |
| `CellEdge` | Removed |
| `CellGeometry` | Removed |
| `CellGeometryEdge` | Removed |
| `CellNode` | Removed |
| `CellSegment` | Removed |
| `CellVector` | Removed |
| `ConicalFrustum` | Same name for a bounded shell profile. Review the arguments. |
| `ConstantStiffnessField` | Removed |
| `Cylinder` | Same name for a bounded shell profile. Review the arguments. |
| `DEFAULT_FRAME` | Removed. Fixed local axes and engineering shear |
| `DEFAULT_STRAIN_CONVENTION` | Removed. Fixed local axes and engineering shear |
| `Ellipsoid` | Removed |
| `EnergyHomogenizer` | Wall with sheet, grid and core layers |
| `FlatPlate` | Removed |
| `Frame2D` | Removed. Fixed local axes and engineering shear |
| `GeneralizedResultant` | Three components each for strain, curvature, membrane force and moment |
| `GeneralizedStrain` | Three components each for strain, curvature, membrane force and moment |
| `HomogenizationFailure` | Removed |
| `HomogenizationInputError` | Removed |
| `HomogenizationNumericalError` | Removed |
| `HomogenizationResult` | Wall with sheet, grid and core layers |
| `HomogenizedStiffnessField` | Removed |
| `Homogenizer` | Removed |
| `HyperelasticModel` | Removed |
| `IsotropicMaterial` | Unchanged |
| `LaminatedThinWallSection` | [Equivalent axial modulus](user-guide/prepared-wall.md#approximate-a-laminated-blade) for a balanced, symmetric blade |
| `LaminatedWallSegment` | [Equivalent axial modulus](user-guide/prepared-wall.md#approximate-a-laminated-blade) for a balanced, symmetric blade |
| `MemberLoads` | state.rib_forces() and state.rib_stress() |
| `OrthotropicPlyMaterial` | Unchanged |
| `OrthotropicStiffnessCoefficients` | [Barred coefficient table](user-guide/sp8007-data-handoff.md) |
| `Ply` | Sheet(thickness, material, angle=...) |
| `ReducedOrthotropicProperties` | [Membrane compliance](user-guide/solver-handoff.md#reduced-orthotropic-properties) |
| `SectionProperties` | Removed |
| `Sphere` | Same name for a bounded shell profile. Review the arguments. |
| `SphericalCap` | Same name for a bounded shell profile. Review the arguments. |
| `StiffenerFamily` | Rib(width, pitch, angle=...) |
| `StiffnessCache` | Removed |
| `StiffnessField` | Removed |
| `StiffnessSymmetryError` | ValueError |
| `StrainConvention` | Removed. Fixed local axes and engineering shear |
| `Surface` | Removed |
| `SurfacePoint` | Removed |
| `ThermalResultants` | wall.thermal, six resultants per degree |
| `ThinWallSection` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `ThinWallSegment` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `ValidityContext` | Shell resolution and SpacingLimits |
| `ValidityReport` | Shell resolution and SpacingLimits |
| `ValidityThresholds` | Shell resolution and SpacingLimits |
| `__version__` | Unchanged |
| `blade_section` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `braced_orthogrid_cell` | Grid with a Rib per straight family |
| `cell_thermal_resultants` | wall.thermal, six resultants per degree |
| `channel_section` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `check_cell_geometry` | Removed |
| `diamond_cell` | Grid with a Rib per straight family |
| `equilateral_isogrid_cell` | isogrid |
| `equilateral_star_cell` | Removed |
| `generalized_resultant` | Three components each for strain, curvature, membrane force and moment |
| `generalized_strain` | Three components each for strain, curvature, membrane force and moment |
| `graph_unit_cell` | Removed |
| `hat_section` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `hexagonal_grid_cell` | Removed |
| `isosceles_triangle_grid_cell` | Grid with a Rib per straight family |
| `isotropic_plate` | Wall(Sheet(thickness, material)) |
| `kagome_cell` | Grid with a Rib per straight family |
| `laminate_plate` | Wall(*sheets) |
| `laminate_thermal_resultants` | wall.thermal, six resultants per degree |
| `layup` | layup(material, ply_thickness, notation) returns sheets |
| `member_loads` | state.rib_forces() and state.rib_stress() |
| `orthogrid_cell` | orthogrid |
| `regular_hexagonal_grid_cell` | Removed |
| `sandwich_hexagonal_core_cell` | sandwich with Core.honeycomb or measured core data |
| `sandwich_orthogrid_core_cell` | sandwich with a Grid |
| `sandwich_star_core_cell` | Removed |
| `shift_reference_surface` | Wall datum and offset |
| `star_cell` | Removed |
| `stiffener_family_cell` | Grid with a Rib per straight family |
| `superpose_abd_stiffnesses` | Stack layers in one Wall or supply one measured Section |
| `sweep` | wall.resize with arrays, or model.sweep |
| `tee_section` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `thin_wall_section` | Draw the web and flanges as Grid layers and specify GJ as needed |
| `unidirectional_cell` | Grid with a Rib per straight family |
| `validity_report_for_stiffness` | Shell resolution and SpacingLimits |
| `zee_section` | Draw the web and flanges as Grid layers and specify GJ as needed |
