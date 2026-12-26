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

## How the ring moves a shell end

An eccentric connection moves when its ring spins. Omitting that part of
the motion loses the moment carried by an offset force. In the reference
axial, radial and hoop frame let \(u,v,w\) denote the displacements,
\(R\) the radius and a prime the derivative with respect to azimuth.
The deformed hoop direction is

\[
 t=(u',v'-w,R+v+w'),\qquad h=t/\|t\|.
\]

Take \(e_3\) along the undeformed hoop. Rotate \(e_3\) into \(h\) along
the shorter arc. For \(i=1,2\) the other two columns of this rotation
are \(e_i-h_i(h+e_3)/(1+h_3)\). This follows by reflecting first in
the plane normal to \(e_3\), then in the plane normal to \(h+e_3\).
The columns are orthonormal and the rotation fixes the direction
perpendicular to the two hoop vectors. The Fourier model requires
\(t_3>0\). The drawing model rejects a nonfinite residual or tangent
but does not impose this orientation check. Inspect the deformed
attachment ring before using a large-rotation result.

Apply the independent ring spin in this transported plane. The offset
moves with the ring, and each shell can add its own relative translation
and rotation. For end motion \(f(z)\) and work-conjugate force \(p\),
the generalized force is \(Df(z)^T p\). The tangent includes its
derivative at fixed \(p\). This term accounts for the work of the
current force as the offset turns.

The implementation differentiates the rotation and normalization by
the chain rule and takes a complex step of \(10^{-30}\) in each
coordinate to form the two derivative matrices. The imaginary term
in the Taylor expansion of \(f(z+i\epsilon e_j)\) is
\(\epsilon\,\partial_j f+O(\epsilon^3)\). The same expansion applies
to \(Df(z)^T p\). The norm in that extension uses \(\sqrt{t^T t}\)
without conjugation. The drawing model also carries the derivative
of the end motion along the ring. The rigid rotation check in
`tests/test_stage_mechanics.py` and the independent derivatives in
`tests/test_numba_reference.py` exercise these maps.

## A free vessel

Changing the position of an unloaded tank costs no strain energy. A test of the
full tangent would therefore give a zero pivot even on a sound vessel. Order
zero contains axial translation and spin. Order one contains lateral translation
and tilt in the two transverse planes. Tensyl chooses a reference for each of
those motions left free by the supports. It checks the omitted balance equations
after the solve. A load that needs a reaction there requires a physical support.
For an axial dead load, restrain tilt or provide two lateral holds at distinct
stations before testing order one.

For equilibrium, divide moments and forces conjugate to slopes by the larger
of the axial length and maximum nodal radius. A short element can still amplify
roundoff in a bending row. For ordinary Fourier coordinates, let \(d_i\) be
the square root of the absolute initial tangent diagonal, \(L_i\) the length
scale of coordinate \(i\) (one for translations), and \(d_t\) the median
among translation rows. The force check uses

\[
 \max_i \frac{|r_i|}{L_i F}
 \max\left(0.1,\min\left(1,\frac{L_i d_t}{d_i}\right)\right).
\]

A zero diagonal retains the ordinary force scale. The reference \(F\) includes
the largest applied action per radian and the pressure scale
\(\max |p| R_{\max}^2\). A restart near equilibrium therefore retains a
meaningful denominator. Newton must also give a small displacement correction.
Local angular enrichment keeps its own diagonal work scaling.

The regression in `tests/test_shell_equivalence.py` compares the two coordinate
systems on the [example tank](../getting-started/first-tank.md) with 160, 320,
480 and 640 elements. Orders 0 through 8 give a first sampled loss at 44.308 kPa
external pressure in order 5. This checks coordinate and load assembly. Both
calculations share the element energy.

## Pressure and stability on a graph

For the current surface X the per-radian pressure work uses the oriented
area vector ∂θ X × ∂s X. The derivative includes changes of both tangents
and the pressure gradient. With a prescribed spatial plane at \(h\),
the pressure head is \(\rho\max(0,a(h-x))\). See MIT 2.016 Hydrodynamics,
Reading 2 (2005), p. 6. Hold \(h\) fixed in the variation. On the wet side
\(\delta p=-\rho a\,\delta x\), and on the dry side it is zero. The head
vanishes at the intersection so its moving limit adds no line force.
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

## Thermal load on a linear ring assembly

For a linear equilibrium, form the elastic stiffness on the unloaded
reference geometry. Evaluate the thermal force and moment at zero
displacement and include them in the right-hand side. With fixed
material data, doubling a prescribed uniform temperature change
doubles the linear displacement and reaction. The same rule holds
for the local contribution from each replacement strip. Including
initial stress in the stiffness here would change the problem as the
load increased.

In a nonlinear equilibrium the [energy](shell-energy.md) gives both
the thermal force and the contribution of the current stress to the
tangent. Keep this term when testing the loaded state for stability.
The plain and landed cylinder tests in `tests/test_shell_equivalence.py`
compare the linear displacement, forces and moments independently
through the narrow band and the explicit rings.

## Independent shell comparison

The reference uses full-circumference quadratic shell elements in
[CalculiX 2.23](https://www.dhondt.de/ccx_2.23.pdf), sections 6.2.14
and 7.5. The comparison uses a 10 mm isotropic sheet, E = 70 GPa and
ν = 0.3. Both models use the midsurface and SI units. The static cases
use small displacement. The buckling case compares first-order
predictions from the unloaded structure.

| Output | Tensyl, 64 meridional elements | CalculiX, 96 around × 48 along |
|---|---:|---:|
| Cylinder midspan radial displacement, μm | 121.43 | 120.93 |
| Cylinder end axial displacement, μm | 59.98 | 60.88 |
| Cylinder axial reaction, kN | −314.159 | −314.159 |
| Spherical cap pole axial displacement, μm | −67.32 | −66.92 |
| Cap axial reaction at fixed nodes, kN | 47.64 | 46.86 |
| Three-way ring axial displacement, μm | −68.83 | −68.82 |
| Three-way ring radial displacement, μm | 57.77 | 57.03 |
| Base axial reaction with the branch, kN | 300 | 300 |
| Compressive bifurcation estimate, MN | 26.269 | 26.041 |
| Circumferential order | 9 | 9 |

The 1 m radius, 2 m long cylinder has one clamped end. Pressure of
100 kPa includes thrust on the other end. The spherical cap has
radius 1 m, half angle 0.4 radians, clamped rim and the same pressure.
In the junction case an inward taper starts at midspan. The straight
and tapered branches carry 200 and 100 kN compression. For buckling,
restrain the two transverse translations at the loaded end of the
straight cylinder and apply pure axial compression.

The cap reaction from CalculiX sums printed forces on restrained nodes.
It omits part of the distributed load at that boundary. The geometric
thrust is π sin²(0.4) × 100 kN. The printed reaction rises from 46.24
to 46.86 kN with refinement. The two formulations differ in transverse
shear and end treatment. The coarsest CalculiX mesh gave order zero
and 26.702 MN. The next two gave order nine and 26.145 and 26.041 MN.
The change of family matters even where loads are close. The comparison
does not validate nonlinear collapse or an empirical allowable.

Reproduce the full shell reference with
`uv run --extra solver python validation/scripts/stage_reference.py /tmp/ccx-stage --hoop 96 --spans 48`
using a fresh output directory and the local validation environment.
The script has no dependency on Tensyl. The first exploratory deck used
negative P and compressed the barrel. The final deck uses positive P
for the stated outward node ordering. Input hashes, mesh settings and
results are in `validation/stage-comparison.json`. Run
`uv run --extra solver python benchmarks/stage_comparison.py` for the
corresponding Fourier calculations.
