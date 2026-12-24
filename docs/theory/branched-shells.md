# Stability inside a shell span

A barrel can buckle while both end rings stay nearly motionless. To retain that
mode, check each constrained span interior as well as the junctions. With
interior coordinates i and retained ring coordinates b, elimination gives

\[
 S = K_{bb}-K_{bi} K_{ii}^{-1}K_{ib}.
\]

Solve the banded interior systems rather than storing their inverse. For a
Hermitian tangent with nonsingular interior, the signs of the quadratic form
are the combined signs of the interior and S by block congruence
([Haynsworth, 1968](https://doi.org/10.1016/0024-3795%2868%2990050-5)).
Positive definiteness requires positive pivots in both. At a singular interior
the reduction cannot establish a critical load. Inspect the full tangent and
bracket the loss on equilibrated states.

The independent matrix test assembles three ends, including two with the
same orientation, by summing virtual work. It reverses the input order and
compares the full solution with interior back substitution. A diagonal
two-coordinate example crosses zero in the interior with constant ring
stiffness. Neither test by itself validates the shell interpolation.

## Pressure and stability on a graph

For the current surface X the per-radian pressure work uses the oriented
area vector ∂θ X × ∂s X. The derivative includes changes of both tangents
and the pressure gradient. For an inventory V with level h, implicit
differentiation gives dh = −(∂V/∂q)dq / (∂V/∂h). The head vanishes at
the wet boundary. Its moving limit contributes no additional line force.
The spatially uniform level adds one outer product per filled cavity.
The area and pressure remain attached to the chosen shell datum.

At a free edge the derivative can be nonsymmetric. See the
[pressure load stiffness derivation](https://docs.software.vt.edu/abaqusv2026/English/SIMACAETHERefMap/simathe-c-shearflexshells.htm).
For these cases Tensyl follows the real determinant orientation using
pivoted LU, tests both scaled null vectors and perturbs the actual residual
in the two real phases of a candidate mode. A complex determinant phase
leaves the calculation unresolved. An even number of crossings can escape
this test. It gives no flutter or dynamic stability prediction.

The symmetric test uses the full constrained elastic tangent. The mode
must change the sign of its quadratic work across the bracket. The
[linear prediction](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEANLRefMap/simaanl-c-eigenbuckling.htm)
uses the derivative of this tangent along the selected equilibrated path.
Two central differences with factor changes of 0.001 and 0.0005 check
sensitivity to spacing. The nonlinear continuation adds a secant plane to the
residual and solves the bordered sparse system through a turning point.
See [static continuation](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEANLRefMap/simaanl-c-postbuckling.htm)
and the [cap benchmark](../user-guide/continuation.md).

## Frozen restraints

For a [substructure](https://docs.software.vt.edu/abaqusv2026/English/SIMACAETHERefMap/simathe-c-superelements.htm),
eliminate omitted coordinates at the installed equilibrium. Subtract
the retained tangent on the same cut slots to avoid counting those
shells twice. The resulting contribution to the residual is
`f₀ + Kcut (q − q₀)`. Its negative is the external action on the
retained hardware. Store the contribution in the common ring frame and
retain any private end motions. Test the omitted block before reduction.
The reference pressure continues to follow the selected shell. The
omitted stiffness stays fixed. Tests compare the small response of a
preloaded common dome with its installed response and check the coupling
of two cuts against the axial stiffness of a parallel cylinder.
