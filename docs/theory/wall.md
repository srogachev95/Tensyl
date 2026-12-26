# Layered walls

What holds the faces apart matters as much as the material in the faces.
A light core can give a sandwich a high bending stiffness and still let the
faces slide enough to change its buckling load. The wall calculation keeps
these two effects separate.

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
