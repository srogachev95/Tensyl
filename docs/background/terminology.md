# Terminology

## ABD Stiffness

The local law between membrane strains, curvatures and the six
mechanical resultants. A `Section` holds this matrix at a specified
reference surface. Transverse shear has two separate stiffnesses.

## Concept Model

| Tensyl object | Engineering meaning |
| --- | --- |
| `IsotropicMaterial`, `OrthotropicPlyMaterial` | Elastic properties, optional density and thermal expansion |
| `Sheet` | A material layer with thickness and orientation |
| `Rib`, `Grid` | A straight family and the layer containing one or more families |
| `Core` | A spacer carrying transverse shear |
| `Wall` | A stack of layers and the section properties they determine |
| `SectionState` | Deformation, resultants and any available stresses |

## Name Mapping

A *rib*, *stiffener*, and beam *member* refer to the same modeled contribution
here. A *skin* is the plate or laminate between the ribs. A *repeat cell* is the
area whose member energy is spread over the equivalent plate.

## ABD Blocks

`A` is membrane stiffness (N/m), `B` is membrane–bending coupling (N), `D` is
bending and twisting stiffness (N m), and `shear` gives transverse shear stiffness
(N/m). [The plate relation](../theory/equivalent-stiffness.md) defines their order.

## Resultants

Membrane and transverse shear resultants are forces per panel width. Moment
resultants are moments per width, giving units N m/m = N in SI. A recovered
rib force, by comparison, is the force in one physical rib.

<span id="why-not-scalar-equivalent-modulus"></span>
## Equivalent Modulus

A modulus obtained by reducing the membrane stiffness at a selected shell
thickness. Use [reduced orthotropic properties](../user-guide/solver-handoff.md#reduced-orthotropic-properties)
when the downstream model calls for material constants.

## Stiffener Pitch and Cell Area

Measure pitch normal to a straight rib. A unit width of panel contains
one over pitch ribs. Its energy is the sum of their line energies.

## Eccentricity

Signed distance along `+n` from the panel reference surface to the effective rib
centroid. It creates membrane–bending coupling about that reference.

## Tangent Plane

The locally flat plane spanned by surface directions `e1` and `e2`. Tensyl
assembles each wall's stiffness in that plane and places it on the surface
through a stiffness field.
