# Tensyl

Estimate the strength and elastic buckling of a shell of revolution.
Describe the meridian, walls, supports and load cases once. Use the same
smeared stiffness to recover nominal feature stresses and to check
whether the loaded shell can buckle.

**[Run the joined tank example](getting-started/first-tank.md)** ·
[Install from this checkout](getting-started/installation.md) ·
[Review the evidence](validation/index.md)

## First Workflow

A pressurized vessel has an orthogrid barrel and two heads. Start with
the skin midplane, tell Tensyl which side carries the ribs and join
the parts at their tangencies. An 80 kPa fill case gives about 120 kN/m
of hoop force. On a separate external-pressure path a five-wave barrel
mode controls. The [worked example](getting-started/first-tank.md)
shows what to check before using either result.

## What Tensyl Computes

- A [prepared wall](user-guide/prepared-wall.md) keeps the physical
  drawing alongside stretching, coupling, bending and shear stiffness.
  Use a plain sheet, a laminate, a named grid or a custom member layout.
- A [shell assembly](user-guide/assembly.md) uses a one-dimensional
  meridional mesh and circumferential Fourier modes. The default solve
  includes finite rotation with small elastic material strains.
- The [strength calculations](user-guide/strength.md) reconstruct
  strains, resultants, member loads and nominal skin and rib stresses.
  The [buckling search](user-guide/stability.md) tests the tangent about
  the loaded equilibrium. Inspect mode spacing, competing orders and
  mesh refinement before applying engineering design rules.
- [Design sweeps](user-guide/design-sweeps.md) reuse geometry across
  candidate walls. [Sensitivities](user-guide/sensitivity.md) measure
  changes in mass, stresses and isolated critical loads.

## Documentation Map

| Question | Where to go |
| --- | --- |
| How do I start with a plate? | [Skin stiffness](getting-started/first-abd-stiffness.md), [stiffeners](getting-started/first-homogenized-cell.md), [loads and results](getting-started/use-the-result.md) |
| How do I describe a physical wall? | [Materials](user-guide/materials-and-laminates.md), [sections](user-guide/beam-sections-and-cells.md), [patterns](user-guide/rib-patterns.md) |
| How do I apply pressure, temperature and bending? | [Pressure equilibrium](user-guide/equilibrium.md), [coupled harmonics](user-guide/coupled.md) |
| What determines accuracy? | [Shell energy](theory/shell-energy.md), [grid spacing and wavelengths](user-guide/resolution.md), [verification](validation/index.md) |
| What does a particular function accept? | [Shells](api/shells.md), [walls](api/cells-and-sections.md), [studies and sensitivities](api/studies.md) and [core types](api/core.md) |

<span id="what-tensyl-is-not"></span>
The shell model is for preliminary design. Smearing loses the position
of individual ribs and local stress concentrations. Use a separate
detailed assessment for pocket buckling, crippling, attachments, fillets,
cutouts and any case where the structure has too few bays per wavelength.
Keep allowables, empirical knockdowns and project margins in the sizing
application.

This handbook describes the development checkout. The published
[0.4.0 release](https://pypi.org/project/tensyl/0.4.0/) contains the earlier
section tools. Its [release notes](https://github.com/srogachev95/Tensyl/blob/v0.4.0/CHANGELOG.md)
cover migration from 0.3.1.
