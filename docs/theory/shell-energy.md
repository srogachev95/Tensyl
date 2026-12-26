# Shell energy and pressure work

A rigid rotation can move a shell far from its starting position without
stretching the skin. The element measures deformation from the change in
surface metric and curvature. It keeps the elastic section in the material
frame. This is the thin-shell model in
[Ciarlet and Mardare, pp. 44–46](https://www.ljll.fr/~mardare/recherche/pdf/introshells.pdf#page=44),
with engineering shear and curvature signs chosen to match Tensyl.

## Reference measures

Let \(s\) be arc length in the reference meridian and \(\theta\) the
azimuth in the right-handed cylindrical coordinates \(x,r,\theta\).
Project the two covariant derivatives onto the reference scales with
factors \(1,-1/r\). The minus sign places axis 2 against increasing
azimuth. Apply the two scale factors to each second derivative **after**
taking derivatives in the original chart. Use the current outward unit
normal for the deformed second fundamental form.

With \(a,b\) the scaled first and second fundamental forms, and subscript
0 indicating the reference surface, the measures are

\[
E = \tfrac12(a-a_0),\qquad K=b_0-b.
\]

Pack \(E_{11}, E_{22}, 2E_{12}, K_{11}, K_{22}, 2K_{12}\) into
\(\eta\). The elastic energy per unit undeformed area is
\(\eta^T C\eta/2-\eta^T r_T\) up to a constant independent of motion.
The prepared section supplies \(C\) and the imposed thermal resultants
\(r_T\). This Kirchhoff–Love model omits transverse shear deformation.
Check thick or shear-flexible construction against an appropriate model.

## Pressure

For a closed cavity with controlled uniform pressure the external potential
is \(-p\Delta V\). The divergence of the Cartesian vector
\((0,y/2,z/2)\) is one. Integrate its flux through the deformed surface to
get the volume. Planar end disks perpendicular to x have zero flux, yet a
change in end position changes the enclosed volume. The resulting load
includes pressure thrust. Adding that thrust again would double it.

## Parallel pressure face

Choose a single outward distance \(z\) from the reference surface.
The moving pressure face is \(y+z n\), with \(y\) the current reference
position and \(n\) its current normal. At an intermediate height \(h\)
the ratio of parallel area to current area is
\(\det(I-h a^{-1}b)=1-2hH+h^2G\). See the shape operator argument in
[Dumas (2009), Theorem 1](https://www.dumas.io/teaching/2009/spring/math442/handouts/normal.pdf).
Here \(H=\mathrm{tr}(a^{-1}b)/2\) is negative on a convex sphere and
\(G=\det(a^{-1}b)\). Let \(J\) denote the area stretch on the shell datum.
Integrate in \(h\) first to get

\[
\Delta V_z = \Delta V +
\int_{A_0}\left[z(J-1)-z^2(JH-H_0)
+\frac{z^3}{3}(JG-G_0)\right]\,dA_0 .
\]

Evaluate the changes directly to retain small displacements. This formula
uses the same first and second fundamental forms already in the strain
energy. The last term integrates to zero for a smooth, closed surface
of unchanged topology. Keeping the full expression also permits a check
on an individual element. Both the equilibrium force and the pressure
part of the loaded tangent follow from this single potential. The optional
fifth reference coordinate selects this calculation only when \(z\ne0\).

For an independent check, extrude \(r=R+a\cos(n\theta)\) to a length
\(L\). The cross section has area \(A=\pi(R^2+a^2/2)\) and perimeter
\(P=\int\sqrt{r^2+r_{,\theta}^2}\,d\theta\). Its parallel volume is
\(L(A+zP+\pi z^2)\) before a cusp forms. The tests compare the change
in this quantity with direct integration of the shell potential. Other
checks use finite spherical dilation, sealed cylinder thrust and the
pressure derivative of the radial displacement.

## Axial pressure gradient

For a controlled spatial pressure \(p(x)=p_0+g x\) over a sealed
cavity \(\Omega\), take the external potential

\[
\Pi_p = -p_0 \Delta V_z - g\Delta M_z,\qquad
M_z = \int_{\Omega_z} x\,dV.
\]

Here \(g\) denotes the **signed pressure gradient**. A hydrostatic
example with \(x\) pointing upward uses minus the fluid density times
the acceleration magnitude. See [MIT 2.016 Hydrodynamics, Reading 2
(2005), p. 6](https://ocw.mit.edu/courses/2-016-hydrodynamics-13-012-fall-2005/e39d56269e95a75014c8e9a87b1324e4_2005reading2.pdf#page=6).
The solver accepts the gradient in consistent units directly.

The [divergence theorem](https://math.mit.edu/~poonen/02/notes.pdf#page=124)
applied to \(x(0,y/2,z_{\rm cart}/2)\) gives \(M\) on the datum. Use
the spatial axial coordinate in the integrand. At signed height \(h\)
it becomes \(x+h n_x\), so the additional first moment on a parallel
face is

\[
M_z - M = \int_{A_0} J\left[
x\left(z-z^2H+\tfrac13 z^3 G\right)
+n_x\left(\tfrac12 z^2-\tfrac23 z^3H+\tfrac14 z^4G\right)
\right]\,dA_0.
\]

Subtract the corresponding undeformed values. Differentiating the
whole potential gives both the load and its tangent. A rigid axial
translation by \(d\) changes the first moment by \(d V_z\), giving the
independent net force check \(F_x=gV_z\). Linear geometry evaluates
this force on the reference cavity. Nonlinear geometry uses its current
volume. Reactions must also include any other applied axial forces.

Tests integrate a stretched, translated, bulged tube by disks on its
actual offset profile. They check reciprocity between uniform pressure
and gradient, as well as the change in critical multiplier in two
complete neighboring searches. Neither the fluid mass nor the wetted
surface is solved for. A moving free surface or a prescribed fixed mass
needs additional physics.

## Discretization and checks

Use Hermite displacement fields on the exact reference geometry.
Straight meridians use cubic interpolation. Curved elements use the
space spanned by \(1,\xi,\cos(a\xi),\sin(a\xi)\), where \(\xi\) runs
from zero to one and \(a\) is the angle swept by that element's
generating parameter. Determine the four coefficients by the two end
values and two end derivatives. For short arcs use the scaled basis
\((1-\cos(a\xi))/a^2\) and \((a\xi-\sin(a\xi))/a^3\). These tend
to \(\xi^2/2\) and \(\xi^3/6\).

This choice follows from the rigid-motion check. A rigid displacement
is affine in the original Cartesian position. Both coordinates of
a circular or elliptical meridian lie in the chosen space. Cubic
polynomials on an exact ellipse would introduce artificial strain
during a rigid rotation. The tests rotate curved shells by 0.73 radians
about a transverse axis and check all six strains, using the first three
Fourier orders to represent the motion in the cylindrical frame.

Inside a part, adjacent elements share three displacements and their
derivatives with respect to meridional arc length. At a joint, share the
displacements and the tangent plane. Allow the two sides to stretch and
shear by different amounts. Integrate per radian, so a total
circumferentially distributed end force contributes
\(F/(2\pi)\) to the work of the uniform mode.

## Force and tangent at a quadrature point

The pressure force follows the shell as it deforms. Its derivative
therefore contributes to the stiffness used for both the equilibrium
correction and the buckling test. The following expressions differentiate
the same potentials as above. Numba compiles the calculation in double
precision.

Collect the three displacement components and their derivatives in
\(x=(u,u_{,s},u_{,ss},u_{,\theta},u_{,s\theta},u_{,\theta\theta})\).
The linear map \(y=Lx=(d_s,d_h,d_{ss},d_{hh},d_{sh})\) includes the
rotation of the cylindrical basis. For example, with
\(Wv=(0,-v_\theta,v_r)\), \(d_h=-(u_{,\theta}+Wu)/r\).
Write \(A=T+d_s\) and \(B=H+d_h\), where \(T=(t_x,t_r,0)\) and
\(H=(0,0,-1)\) are the two reference tangents. Then

\[
g=A\times B,\quad J=|g|,\quad n=g/J,\quad
P=(I-nn^T)/J,\quad \delta n=P\,\delta g .
\]

For two independent variations \(a,b\), the only mixed terms of the
area vector are \(g_{ab}=A_a\times B_b+A_b\times B_a\). Differentiating
the unit normal once more gives

\[
n_{ab}=P g_{ab}
-\frac{(n\cdot g_a)n_b+(n\cdot g_b)n_a}{J}
-n(n_a\cdot n_b).
\]

Each curvature strain has the form \(n\cdot m_i+\text{constant}\).
Its vector \(m_i\) changes by \(-\delta d_{ss},-\delta d_{hh}\) or
\(-2\delta d_{sh}\), respectively. Thus its mixed variation is
\(n_{ab}\cdot m_i+n_a\cdot m_{i,b}+n_b\cdot m_{i,a}\).
The membrane terms follow directly from the three products of \(A,B\).
With \(S=C\eta-r_T\), the internal work and tangent per reference area are

\[
\Pi_a=S^T\eta_a,\qquad
\Pi_{ab}=\eta_a^T C\eta_b+S^T\eta_{ab}.
\]

Subtract the corresponding variations of pressure work. On the datum
the current volume flux is \((0,r+u_r,u_\theta)\cdot g/2\).
An offset face adds a function of the six strains and \(J-1\).
Use \(J_a=n\cdot g_a\) and
\(J_{ab}=J(n_a\cdot n_b)+n\cdot g_{ab}\). A gradient also needs the
current axial station and the axial component of \(n\) in the first
moment. Retaining these terms lets a rigid axial translation change the
pressure force in a spatial pressure field.

In the uniform, order-zero calculation on the datum, only eight entries
of \(x\) enter the work. Axial translation drops out and the angular
derivatives vanish. For the stability test, perturbations can vary with
azimuth even at that same equilibrium. The solver uses all 18 entries
and substitutes \(i n\) and \(-n^2\) for the angular derivatives of a
Fourier perturbation of order \(n\).

The test suite checks a finite rigid rotation
with translation, a cylindrical stretch with an independently calculated
volume change, a uniform strain patch across unequal element lengths and
the derivative of virtual work by centered perturbation of a curved,
eccentric, thermally loaded element. Agreement checks the discrete
mechanics. It does not set a permissible pressure.

## Tangent plane at a change of section

Consider two cylinders of unit radius, thickness 6 and 2 mm and zero
Poisson ratio under 200 kN axial tension. Linear membrane equilibrium
requires 31,831 N/m on **each** side. With the same Young's modulus in
both walls, the thin side stretches three times as much. Sharing all
three derivatives would impose equal strain at the joint at every mesh
size. The test suite checks one-sided force balance and the corresponding
finite-stretch calculation. A second check uses torque and the jump in
engineering shear.

To derive the joint condition, call the reference meridional tangent,
outward normal and positive azimuthal vector \(t,n,h\). Write the common
deformed hoop derivative per unit reference arc as
\(a t+d n+(1+z)h\). Write the meridional derivative on either side as
\((1+e)t+w n+g h\). Orthogonality to one shared normal proportional to
\(n-\beta t-\psi h\) gives

\[
\psi=(d-\beta a)/(1+z),\qquad
w=(1+e)\beta+g\psi .
\]

The joint has three translations, one rotation parameter \(\beta\)
and independent \(e,g\) on each side. This parameterization needs a
positive azimuthal projection \(1+z\) and positive projected area
\((1+e)(1+z)-ag\). Stop before the surface folds or rotates out of this
chart. The solver uses the first and second variations of the slope
relation. Omitting the term from force times the second derivative of
the constraint would change the stability calculation.

### A longitudinal edge

The same relation holds in an orthonormal frame with the first
direction across the bond, the second normal to the reference shell
and the third along the bond. For a straight longitudinal land on a
cylinder these directions are positive azimuth, outward radial and
axial. The two sides share \(a,d,z,\beta\). Each side has its own
\(e,g\). At rest the first variation is \(\delta w=\delta\beta\).
This leaves two independent jumps in the in-plane derivatives and
no jump in the normal derivative.

With these eight inputs collected in \(x\), write \(y=\phi(x)\) for
the two sets of tangent increments and \(J=\partial\phi/\partial x\).
For force \(f\) conjugate to \(y\) and its derivative \(K\), the
corresponding force and tangent in the eight coordinates are

\[
 J^T f,\qquad J^T K J+\sum_{i=1}^2 f_{w_i}\,\nabla^2 w_i.
\]

Only the two transverse normal slopes contribute a second derivative.
The local test applies the shell energy on both sides, including an
offset section and unequal thermal resultants. It checks the normals
by cross products and the tangent by perturbing the force.

#### How to keep the plane between nodes

A constraint at a node does not fix the relative rotation halfway
along the edge. I tested the following extension in a separate
cylinder equilibrium calculation. The installed sharp strip still
requires linear geometry.

Write the displacement components as \((u,v,h)\) in the axial,
radial and positive azimuthal directions, and put \(y=R\theta\).
The common tangent along the edge has increments
\((a,d,z)=(h_s,v_s,u_s)\) in the edge frame. The transverse tangent
on side \(i\) has increments \(e_i=h_{y,i}+v/R\), \(g_i=u_{y,i}\)
and \(w_i=v_{y,i}-h/R\). The last terms in \(e_i\) and \(w_i\)
account for rotation of the cylindrical basis.

Let the panel be side 0. Recover its normal parameters from its actual
tangents and correct only the land, side 1. With
\(D=(1+z)(1+e_0)-a g_0\),

\[
 \beta=\frac{(1+z)w_0-dg_0}{D},\qquad
 \psi=\frac{(1+e_0)d-a w_0}{D},\qquad
 \Delta=w_1-w_0=\beta(e_1-e_0)+\psi(g_1-g_0).
\]

Require positive axial stretch and positive projected area on both
sides. A smooth motion, including a rigid rotation, needs no correction.

A second difficulty arises at the next meridian node. The cubic
displacement has a continuous first derivative, but its second
derivative can jump. Extending \(\Delta\) across the same width
everywhere would then put a kink in the land.

Let \(t\) run from zero to one along this meridian element, let \(b\)
be half the land width and let \(r\) measure distance into the land.
Interpolate the two end values of \(\Delta\) with a cubic \(B(t)\)
having zero end slopes. With \(f(r,b)=r(1-r/b)^2\) inside \(0\le r<b\)
and zero elsewhere, add the radial displacement

\[
 \operatorname{sign}(\mathrm d y/\mathrm d r)\,
 \left[B f(r,b)+(\Delta-B) f(r,4bt(1-t))\right].
\]

The second term loses its support at a node. Its amplitude also
vanishes there, so the displacement and first derivatives match
the neighboring element. At the edge the transverse derivative of
the correction is exactly \(\Delta\). At midwidth both halves meet
with zero correction and zero slope. I split the integration at the
moving break and differentiate both terms twice along the length.
The [finite strip comparison](../validation/wavelet-lands.md#does-the-finite-strip-balance)
checks the resulting forces, tangent and end work.

#### What work crosses the seam?

A check of the clamp reaction can miss an error on one edge. To
compare what the panel transmits with what the land receives, use
the same orientation of increasing azimuth on both sides. Resolve the
forces in the axial, radial and positive azimuthal frame at that edge.
The couple is about the actual edge tangent. Keep the same surface
datum on both sides so the section stiffness includes the offset.

Write \(G_i\) for the three derivatives of the energy per reference
area with respect to displacement derivative \(i\). Let \(l=X_s\)
and \(c=X_\theta\) be the two deformed tangents of the position
\(X\), and let \(S(a,b,c)=(0,-c,b)\) differentiate the rotating
basis. Integrating the virtual work by parts in azimuth gives an
edge term proportional to \(G_{\theta\theta}\) acting on
\(\delta u_\theta\). That vector of forces is normal to the shell.
The variation of the physical transverse tangent also includes
\(S\delta u\). Splitting the transverse tangent into its projections
along and across the edge therefore gives

\[
 A=R\left(G_{s\theta}
    +\frac{c\cdot l}{l\cdot l}G_{\theta\theta}\right),\qquad
 M=R\frac{l}{|l|}\cdot(c\times G_{\theta\theta}).
\]

The first term does work on the along-edge displacement derivative.
The second does work on rotation about the edge. For a reading over
a physical interval \([a,b]\) on the reference cylinder, integrate
the first term by parts along the edge. The mean force per unit
length becomes

\[
 \bar F=\frac{1}{b-a}\left[
   \int_a^b R\left(G_\theta-\partial_\theta G_{\theta\theta}
     +S G_{\theta\theta}\right)\,ds - A(b)+A(a)\right].
\]

The angular derivative acts on the local components. Use the trace
from the section being checked. The two end terms include the work
of twist, even if the averaging interval crosses meridian nodes.
For uniform radial expansion by \(v\), the hoop force must reduce
to \((1+v/R)N_{22}+M_{22}/R\) and the couple to
\((1+v/R)M_{22}\). That test exercises both the lever arm and the
rotation of the frame. Compare interval readings away from a cut.
A finite average gives no point value at a singular end.

### Reading a circumferential joint

Coupled equilibrium projects the corrected slopes onto the retained
harmonics. `solution.joints()` reconstructs both physical normals and
returns the largest sampled angle between them, `normal_gap`, and its
azimuth `theta` in radians. In a linear solve it reports the infinitesimal
rotation mismatch. A small gap checks compatibility only. Refine the
orders, angular samples and meridional mesh and compare the quantities
that govern the design.

## Transverse shear and buckling

The shell energy omits transverse shear, so sandwich buckling loads are
high when core shear matters. To estimate the effect on one wave, let
its slope $q$ be shared between bending rotation $b$ and shear $q-b$.
Minimizing $D_{\rm wave} k^2 b^2 + S(q-b)^2$ over $b$ leaves the fraction
$1/(1+D_{\rm wave} k^2/S)$ of the original bending stiffness. Use the
[relaxed wave stiffness](wall.md#shear-from-equilibrium) for this check.

For a uniform axisymmetric cylinder wave with hoop restoring coefficient
$C$, write $y=D_{\rm wave}k^2$ and $N_0=2\sqrt{C D_{\rm wave}}$.
Minimize $y/(1+y/S)+N_0^2/(4y)$ over positive $y$. For $N_0<2S$ the
stationary point is $y=N_0/(2-N_0/S)$ and the minimum is
$N_0(1-N_0/(4S))$. At the original optimum the fractional loss is half
the shear ratio. This estimate assumes one freely varying wave number.
It does not supply a correction for a general shell mode.
