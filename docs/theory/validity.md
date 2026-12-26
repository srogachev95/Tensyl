<span id="validity-limits"></span>
# Modeling Choices

The equivalent plate represents the average response of a repeating skin-and-rib
construction. Choose its inputs around the deformation you want to study:
the rib strain model, section torsion, reference surface, and the distance over
which the panel response changes.

## The Affine Assumption

Every rib follows the prescribed panel strain and curvature through the
[Nemeth member map](tangent-plane-homogenization.md). This gives a direct energy
calculation from section stiffnesses. The cell has no additional displacement
unknowns to solve.

Allowing ribs to bend and rearrange within a cell can reduce its energy at the
same average panel strain. For compatible beam/skin kinematics,

$$
W_\mathrm{relaxed}(\boldsymbol\eta)=\min_{\mathbf q}
W(\boldsymbol\eta,\mathbf q)\le W(\boldsymbol\eta,\mathbf0)
=W_\mathrm{affine}(\boldsymbol\eta).
$$

Here $\mathbf q$ contains the internal cell displacements. This explains why an
affine model can give a higher stiffness than a model with internal relaxation.
The comparison assumes the same members, connections, and admissible
kinematics. Thin-skinned hexagonal and star patterns are useful candidates for
such a comparison because member rearrangement can govern their response.
See [Nemeth and the homogenization sources](../references.md).

## Choose the Response Scales

Use rib/panel height $h_s$, representative pitch $p$, minimum curvature radius
$R_\min$, and response length $L_\mathrm{response}$ to compare the local cell
with the larger deformation:

| Ratio | Interpretation | Default warning threshold |
| --- | --- | --- |
| $h_s/R_\min$ | Height relative to shell curvature | 0.05 |
| $p/R_\min$ | Pitch relative to shell curvature | 0.05 |
| $p/L_\mathrm{response}$ | Pitch relative to response variation | 0.05 |

For bending or buckling, response length might be a bending variation length or
an estimated buckle half-wavelength. For load redistribution, use the distance
over which the resultants change appreciably. Define it from that response,
rather than automatically using the full part length.

The shell checks both directions at the response location. A drawing
supplies height and repeat spacing. Supply these separately on a
measured section if known. Unknown ratios stay unavailable.

## Interpreting Warnings

Set thresholds with `ts.SpacingLimits`. Inspect the actual wavelength
and the participating part in the [resolution report](../user-guide/resolution.md).
A shear ratio of 0.05 or above calls for a shear-flexible check.
Reducing the mesh size alone cannot establish that smearing is appropriate.

## Section and Connection Idealizations

A thin open blade uses the free-warping torsion estimate. Supply
the rigidity of a closed section explicitly. An [equivalent laminated
blade](../user-guide/prepared-wall.md#approximate-a-laminated-blade)
matches axial stiffness. Check local bending and warping independently.

<span id="out-of-scope-for-the-first-model-family"></span>
The panel stiffness supplies the constitutive part of a structural analysis.
Use a local model for skin-bay buckling, rib crippling, joints, intersections,
and load introduction. Use the panel or shell model for equilibrium, boundary
conditions, imperfections, and global response. This separates the physical
questions at the scales where they occur.

## Coupling That a Reference Shift Cannot Remove

An eccentric rib creates a nonzero `B` block, but part of that coupling can
come from where the analyst put the reference surface. To judge how much
remains after the best common shift, compute a residual as follows.

First express each block in Mandel components:

$$
\mathbf C_M = \mathbf W\mathbf C\mathbf W,\qquad
\mathbf W=\operatorname{diag}(1,1,\sqrt{2}),\quad
\mathbf C\in\{\mathbf A,\mathbf B,\mathbf D\}.
$$

The Mandel basis is orthonormal, so its Frobenius norm is independent of the
chosen axes. Engineering-shear components do not have that property. See
[Brannon's discussion of Voigt and Mandel representations](https://csmbrannon.net/2015/08/10/fourth-order-tensor-tutorial-excerpts-voigt-and-mandel-representations-as-well-as-isotropy-topics/).

The following projection is Tensyl's diagnostic definition. Minimizing
$\|\mathbf B_M-d\mathbf A_M\|_F^2$ gives

$$
d_* = \frac{\langle\mathbf B_M,\mathbf A_M\rangle_F}
                 {\|\mathbf A_M\|_F^2},\qquad
\mathbf B_* = \mathbf B-d_*\mathbf A,\qquad
\mathbf D_* = \mathbf D-2d_*\mathbf B+d_*^2\mathbf A.
$$

The reported residual is

$$
B_\mathrm{residual}=
\frac{\|\mathbf B_{*,M}\|_F}
     {\sqrt{\|\mathbf A_M\|_F\|\mathbf D_{*,M}\|_F}}.
$$

A large residual means one common shift cannot remove the coupling.
Keep the full matrix and use moments about the same datum as the
load application. This residual is an analyst check.
