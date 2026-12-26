# File Format

## Schema

Use `tensyl.io` for a single section. The envelope records
`schema_name: tensyl.external_workflow`, `schema_version: 4`, the
`artifact_type`, producer name and version, optional units and a
`payload`. Units are labels. Choose one consistent system before export.

- A `wall` holds named material properties, ordered `layers`, `datum` and
  `offset`. Each layer follows the [study format](../user-guide/studies.md).
  Use pitch here because a standalone file has no shell radius.
- A `section` holds `kind: section` and a symmetric six by six `abd`.
  Optional fields are `shear` and `pitch` in axis order, `areal_mass`,
  `height` and six `thermal` resultants per degree. A missing value stays
  unknown. Supply explicit zeros when the expansion vanishes.

The first three components are 11, 22 and engineering 12, followed by
the corresponding bending terms. The normal points outward. Files
describe one drawing. Select an array row with `wall.take(i)` first.

## Migration from Version 2

Version 2 and 3 stiffnesses and homogenization results import as
`Section`. The reader checks ordering, frame, symmetry and coupling,
then retains the local ABD block and mass at the original datum.
It keeps shear only for two positive, independent directions.
Preserve the old file for frame orientation, diagnostics, validity
and provenance. An isolated thermal load is insufficient to define
a section. Read it with 0.4 and establish the load per degree.

## Cell Inputs and Sampled Atlases

Open old cells and stored grids with Tensyl 0.4 and export their
stiffnesses. Keep a record of the coordinates of each grid sample.
To recover stresses, [draw the layers](../user-guide/prepared-wall.md).
