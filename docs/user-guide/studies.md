# Share a study

A reviewer needs the physical drawing, pressure direction, supports and
search range to reproduce a buckling result. A table of equivalent stiffnesses
alone loses most of that information. Keep the questions beside the drawing in
one local YAML or JSON file. The same file can contain several load cases and
studies of nearby designs.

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

- Name `materials` and `walls`. A `skin` takes its thickness. An `orthogrid`
  takes its side, skin thickness, overall height and two sets of blade
  dimensions. A `kind: artifact` wall can instead carry a complete inline
  `data` record from [external workflows](external-workflows.md), either a
  canonical cell or ABD stiffness. Include any applicable length, force,
  mass and temperature labels in the same units. Other artifact metadata
  does not supply missing physical dimensions or stress recovery.
- List `parts` from start to end. Each gives a name, surface, wall name,
  element count and optional mesh grading. The surface kinds are
  `cylinder`, `head`, `cone`, `sphere`, `cap` and `arc`.
  [Geometry and joints](assembly.md) have the same checks as in Python.
- Declare a support for every open cut, including a free one. Omit poles.
  `{at: [aft, barrel], edge: {radial: true}}` holds the radial displacement
  of an entire joint ring. Positive pressure acts outward. Use `caps: true`
  for the [pressure thrust at cuts](equilibrium.md).
- Name `cases` and `probes`. For an applied moment, lateral force, torque
  or ring load, include `harmonics`. These are the retained equilibrium
  orders. A stability search can use a wider range. `{through: 80}` means
  every order from zero through 80. For the coupled problem use [both
  phases](coupled.md) and check the wider-space equilibrium error.
- Name `jobs`. A `solve` refers to one case. A `buckling` job scales an
  increment at fixed optional preload. A `sweep` varies named wall
  dimensions on a fixed axisymmetric assembly. `paired` broadcasts lengths
  of one across the other axes. `product` varies the last listed dimension
  fastest. Preserve mapping order when exchanging candidate IDs.

The reader rejects duplicate keys, unknown fields and YAML aliases. Quote
names such as `"on"` and `"off"` that YAML would otherwise interpret as
Booleans. The schema describes shape and types. Preparation also checks
references against actual walls, support locations and probe capabilities.
Only analysis can establish convergence. Use trusted study sizes. Reading a
file never invokes user code or follows a model reference, but the requested
mesh, Fourier orders and design population all consume local resources.
