# Which dimensions matter?

Start with the variables you can actually change. For example, when
you change the gauge of an integrally machined skin at fixed total
height, the web gets shorter. When you change the blade width, only
part of the extra strip adds mass. The intersection already contains
material.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6)
wall = ts.Orthogrid(
    skin_thickness=0.003, total_height=0.025, material=metal, side="inward",
    stringers=ts.Ribs(width=0.002, pitch=0.090),
    rings=ts.Ribs(width=0.0025, pitch=0.120),
)
section = ts.prepare(wall)
slope = section.derivatives()["stringer_width"]
print(slope.areal_mass, slope.abd[0, 0])
wider = section.resize(stringer_width=0.0022)
print(wider.areal_mass - section.areal_mass)
```

The derivative of areal mass here is
\(2700(0.025-0.003)(1-0.0025/0.120)/0.090=646.25\) kg/m³.
An extra 0.2 mm adds 0.12925 kg/m². The axial stiffness contribution
is additive even at a crossing. Its width derivative is \(E h_\mathrm{web}/p\).
See the [orthogonal strip energy](design-sweeps.md).

`section.dimensions` gives the dimensional inputs. Each
`section.derivatives()` entry contains the derivative of `abd`, `As`,
`areal_mass` and the six thermal resultants per unit temperature change
in `thermal`. Unknown mass or expansion gives `None`. For the sheet,
\(A\) scales with gauge and \(D\) with its cube. For orthogrids the
solver evaluates the analytic strip expressions with independent
[complex steps](https://epubs.siam.org/doi/10.1137/S003614459631241X)
and compares the results with centered differences of rebuilt general
energy sections in tests. The reference stays at the skin midplane.

## Use the same dimensions across an assembly

```python
model = ts.Assembly({
    "barrel": ts.Shell(surface=ts.Cylinder(1.5, 4), section=section, elements=64),
}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
print(model.dimensions)
print(model.mass_gradient())
candidate = model.resize({"barrel.stringer_width": 0.0022})
print(candidate.assembly.mass - model.assembly.mass)
```

An assembly names each variable `part.dimension` in drawing order.
`resize` changes only the specified values and reuses the meridian,
quadrature and supports. Existing equilibria still refer to the old
model. The mass gradient integrates the flat areal mass on that same
reference area. Use continuous thickness and pitch for a smooth design
study. Rebuild for available stock or integer counts and analyze those
specific choices. General cells and imported matrices can be fixed
parts of the structure. Use `SectionSweep` for their discrete choices.
