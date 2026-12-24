# Design and study API

Use `import tensyl as ts` for the numerical API and
`from tensyl import study` for [study files](../user-guide/studies.md).
Start with `study.parse(study.example("tank"))`. Inspect the drawing
with `study.validate` or keep the live solutions with `study.run`.

## Design populations

Combine [wall populations](cells-and-sections.md#orthogrid-design-populations)
with a shell using `model.designs`. The
[trade study example](../user-guide/design-sweeps.md) explains how
to keep a candidate ID across chunks, filters and refined meshes.

::: tensyl.walls.population.SkinSweep

::: tensyl.walls.population.SectionSweep

::: tensyl.shells.designs.DesignSweep

## Design sensitivities

Use the [sensitivity guide](../user-guide/sensitivity.md) to choose
the variables held fixed and check the active response or mode.

::: tensyl.shells.variable.DesignVariable

::: tensyl.shells.sensitivity.Linearization

::: tensyl.shells.critical.CriticalSensitivity

## Study files

Run `tensyl schema` for the complete input schema. A saved input carries
consistent physical units. `study.capture` also accepts models made in
Python, including models returned by `trade.design(i)`.

::: tensyl.study._examples.example

::: tensyl.study.schema.parse

::: tensyl.study.schema.read

::: tensyl.study.capture.capture

::: tensyl.study.model.prepare

::: tensyl.study.model.PreparedStudy

::: tensyl.study.runner.validate

::: tensyl.study.runner.run

::: tensyl.study.runner.Run

## Offline inspection

See the [inspection guide](../user-guide/inspection.md) for units,
sampling, export and mode normalization.

::: tensyl.inspection.write_html
