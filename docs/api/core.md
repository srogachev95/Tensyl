# Core API

::: tensyl.core.constitutive
    options:
      show_source: false
      members:
        - ABDStiffnessCoefficients
        - ABDStiffness
        - StiffnessSymmetryError
        - OrthotropicStiffnessCoefficients
        - ReducedOrthotropicProperties
        - shift_reference_surface
        - superpose_abd_stiffnesses

::: tensyl.core.conventions
    options:
      show_source: false
      members:
        - Frame2D
        - StrainConvention
        - DEFAULT_FRAME
        - DEFAULT_STRAIN_CONVENTION

::: tensyl.core.typing
    options:
      show_source: false
      members:
        - GeneralizedStrain
        - GeneralizedResultant
        - generalized_strain
        - generalized_resultant

::: tensyl.core.ThermalResultants

## Operator Storage and Protocol

`ABDStiffness` stores the symmetric 8×8 `tangent_c8` operator. Its `A`, `B`, `D`,
and `As` properties are read-only views in engineering component order.
The energy gives the resultants and tangent through

$$\mathbf r=\partial W/\partial\boldsymbol\eta,\qquad
\mathbf C=\partial^2W/\partial\boldsymbol\eta^2.$$

For the linear plate stiffness, $W=\tfrac12\boldsymbol\eta^T\mathbf C_8\boldsymbol\eta$.
See the small-strain plate model in
[Equivalent-Stiffness Mechanics](../theory/equivalent-stiffness.md).
