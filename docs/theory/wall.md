# Layered walls

What holds the faces apart matters as much as the material in the faces.
A light core can give a sandwich a high bending stiffness and still let the
faces slide enough to change its buckling load. The wall calculation keeps
these two effects separate.

## Energy of a strip

Axis 1 runs along the meridian and axis 2 around the shell. Depth $z$
increases outward from the datum. With engineering shear and twist,
the strain at a point is $e=\epsilon+z\kappa$. Tension is positive.
A strip occupying fraction $f$ of a layer with plane-stress law $Q$
stores energy per reference area

$$
U=\tfrac12 f\int_{z_0}^{z_1}(e-\alpha\Delta T)^TQ(e-\alpha\Delta T)\,dz.
$$

For a sheet, $f=1$ and $Q$ is the rotated plane-stress matrix.
For a straight rib with width $w$, normal pitch $p$, direction
$(c,s)=(\cos\theta,\sin\theta)$ and axial modulus $E$,

$$
f=w/p, \qquad a=(c^2,s^2,cs)^T, \qquad Q=Eaa^T.
$$

The scalar $a^T e$ is the extension along the rib. Integrate once
for each strip. With $I_j=f(z_1^{j+1}-z_0^{j+1})/(j+1)$,

$$
A=\sum I_0 Q,\quad B=\sum I_1 Q,\quad
D=\sum I_2 Q + \sum_{\rm ribs} (GJ/p)tt^T,
\qquad t=(cs,-cs,(s^2-c^2)/2)^T .
$$

A rib twists at rate $t^T\kappa$. For a thin rectangular blade the
open-section estimate is $GJ=Ghw^3/3$ with clear height $h$. Supply
a different rigidity when that thin-strip assumption fails.
These kinematics follow [Nemeth (2011), equations 30–39](../references.md),
with axial extension, bending and torsion for the ribs. See also
[classical laminate theory](../references.md#plates-shells-and-laminates).

Differentiating the energy gives the six mechanical resultants

$$
\begin{bmatrix} N \\ M \end{bmatrix}
=\begin{bmatrix} A & B \\ B^T & D \end{bmatrix}
\begin{bmatrix} \epsilon \\ \kappa \end{bmatrix}
-\Delta T\sum\begin{bmatrix} I_0 Q\alpha \\ I_1 Q\alpha \end{bmatrix}.
$$

The two edges of each strip give its extreme stresses. Rib forces
multiply the axial stress integral by the actual blade width. For
mass, a grid occupies $1-\prod(1-f_i)$ of its layer. This is exact for
one or two families. With three or more it approximates the area of
multiple intersections. Keep the directional energy of each family.

## Why ribs have to continue through a joint

A straight member in uniform tension pulls equally on either side of
a crossing. That balances the joint without any local motion. At a
hexagon corner the directions change. Members can bend as the joint
moves. A model that holds those joints to the panel strain is too stiff.

A periodic calculation allowed the joints to move and compared the
axial stiffness with the affine prediction for the same metal. The
ribs were 0.5 in high, 0.08 in wide and centered on the skin. The hexagon
side was 5/3 in, $E=10$ Msi and $\nu=0.33$.

| Skin thickness | Hexagon / affine | Straight isogrid / affine |
| --- | ---: | ---: |
| 0.10 in | 0.981 | 1.000 |
| 0.04 in | 0.930 | 1.000 |
| Bare grid | 0.0138 | 1.000 |

These are numerical examples for that geometry. The bare hexagon
approaches the bending-dominated scaling $E^*/E \simeq 2.31(w/L)^3$
of Gibson and Ashby, *Cellular Solids*, 2nd ed., chapter 4.
Use a shear core between faces for expanded honeycomb. Assigning it
straight rib stiffness would add about 13% to the axial stiffness
and 4% to the bending stiffness of two 0.03 in aluminum faces on a
1 in core with 1/8 in cells and 0.002 in foil.

## Shear from equilibrium

Take a long sinusoidal wave along axis $i$ with unit curvature in that
direction. There is no strain or curvature across the wave. Set the
longitudinal and in-plane shear forces to zero. With $p=(i,12)$ in
engineering component order, solve

$$
 A_{pp}\epsilon_p=-B_{pi}, \qquad
 D_{\rm wave}=D_{ii}+B_{pi}^T\epsilon_p .
$$

This lets the neutral surface find its own depth even when the grid is
entirely on one side of the skin. Now give the curvature a unit gradient
along the wave. Integrate the resulting gradients of the two in-plane
tractions on a cut normal to $i$, starting with zero shear on the inner
face. Equilibrium gives the transverse shear stress $\tau(z)$ up to a
common sign. With $H$ the layer's shear law per gross area,

$$
 V=\int \tau_i\,dz,\qquad
 S_i=\frac{V^2}{\int \tau^T H^+ \tau\,dz}.
$$

Each layer has linear in-plane stress and quadratic transverse shear
stress. Three Gauss points integrate the energy exactly. The pseudoinverse
$H^+$ lets an isolated rib carry shear along its own length. Rib twist
contributes to bending energy and carries no transverse force in this
calculation.

A solid sheet gives $5Gt/6$. For thin faces with centers separated by $d$
and a core of depth $c$, the result approaches $Gd^2/c$. Each value
answers a separate wave problem. To change axes, rotate the drawing and
repeat the calculation. The pair cannot be rotated as a tensor.

The shell element omits this shear deformation. Treat a sandwich buckling
load as high when the core is flexible and check it with a shear-flexible
model. The wall calculation does not check face wrinkling or core crushing.

## Estimating honeycomb properties

Use supplier data when you have it. To estimate a regular expanded core,
let $L$ be the side length, $t$ the foil thickness and $r=t/L$. Cell size
across flats is $\sqrt3 L$. Each repeat of area $A_c=3\sqrt3 L^2/2$
owns three walls, one doubled along the ribbon. The thickness multiples
are $m=(2,1,1)$. Direct the walls away from one joint along

$$
 n_1=(1,0), \qquad n_{2,3}=(-1/2,\ \pm\sqrt3/2).
$$

Under macroscopic shear $\gamma$, let one set of joints move relative
to the other through the depth by $Lu$. Each wall sees shear
$g_j=n_j\cdot\gamma+u$. Force balance requires
$\sum_j m_j t G g_j=0$, giving $u=-\gamma_1/4$. The walls store energy
per unit core volume

$$
 \frac{GtL}{2A_c}\sum_j m_j g_j^2 =
 \frac{GtL}{2A_c}\left(\frac94\gamma_1^2+\frac32\gamma_2^2\right).
$$

Equating coefficients gives the estimate used here. The four foil
thicknesses per repeat give the density.

$$
 G_{13}=\frac{\sqrt3}{2}rG,\qquad G_{23}=\frac{rG}{\sqrt3},\qquad
 \rho_c=\frac{8r}{3\sqrt3}\rho .
$$

Preventing relative motion gives the upper estimate. The coefficient
$9/4$ becomes $5/2$ and the transverse coefficient stays the same. For
background on bounding by displacement and load, see
[Kelsey, Gellatly and Clark (1958)](https://doi.org/10.1108/eb033026).
The calculation above specializes the energy balance to this geometry.

For 5052 foil with $E=10$ Msi, $\nu=0.33$ and density 0.0972 lb/in³,
a core density of 3.1 lb/ft³ gives 39 and 26 ksi. The
[Hexcel CR III 5052 table](https://www.hexcel.com/wp-content/uploads/2026/01/HexWebHoneycombAttributesandProperties-1.pdf#page=26)
gives typical values of 45 and 22 ksi for the 1/8 in cell at that density.
The estimate ignores adhesive, forming and cell irregularity.
