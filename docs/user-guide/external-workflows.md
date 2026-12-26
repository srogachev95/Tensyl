# External Workflows

Save the drawing if you need to inspect individual stresses later.
Save a section if the supplier gave you only its stiffness.

## Parameter Sweeps

Keep the drawing and its array of dimensions together. Select one
row to send to a colleague. For a complete shell with cases and
results use a [study](studies.md).

## YAML and JSON

```python
import tensyl as ts
from tensyl import io

metal = ts.IsotropicMaterial(70e9, 0.33, density=2700)
walls = ts.Wall(ts.Sheet([0.002, 0.003], metal))
text = io.to_yaml(walls.take(1), units={"length": "m", "force": "N"})
panel = io.from_yaml(text)
assert panel.height == 0.003
```

The same functions work with JSON by replacing `yaml` with `json`.
Use `io.write_json(panel, "panel.json")` and `io.read_json("panel.json")`
for files.

## Traceability

Record the axes and reference surface alongside the model. The
[version 4 file](../api/file-format.md) describes the local section.
It carries no placement in the receiving solver.

## Cell Inputs and Sampled Atlases

<span id="schema"></span>
<span id="migration-from-version-2"></span>
Open archived cells or stored grids in Tensyl 0.4 and export their
stiffnesses. The [migration notes](../api/file-format.md#migration-from-version-2)
explain what survives an import from version 2 or 3.

## Matrices Copied from Papers

Confirm the units, shear convention, reference surface and normal
before entering a matrix. Check both halves independently. Resolve
rounding differences against the source and record any correction
before calling `ts.Section(abd)`.

Next, [hand the stiffness to a solver](solver-handoff.md).
