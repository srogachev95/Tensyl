# Variable stiffness fields

## Sampled stiffness atlas

The 0.4.0 sampling example is retired. Read a saved version 3 atlas
with [the file reader](../api/io.md). It returns a `StoredGrid`.

## Interpretation

Each matrix belongs to its recorded station, frame and reference
surface. The archive supplies no interpolation between samples.

## Pointwise homogenized field

For a new calculation, [prepare a section](../user-guide/prepared-wall.md)
at each distinct set of dimensions. Assign the resulting sections to
the corresponding parts or [lands](../user-guide/lands.md).

## Saving the samples

Keep the original archive to retain its coordinates. To replay a shell
analysis, save the physical drawing as a [study](../user-guide/studies.md).
