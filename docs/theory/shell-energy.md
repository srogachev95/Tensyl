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

## Discretization and checks

Use cubic Hermite displacement fields on the exact reference geometry.
Each node carries three displacement components and three derivatives with
respect to meridional arc length. Adjacent elements share derivatives even
where the curvature changes. This can smooth a strain jump at a property
change. Check one-sided fields and refine near such a joint. Integrate per
radian, so a total circumferentially distributed end force contributes
\(F/(2\pi)\) to the work of the uniform mode.

The solver extra differentiates element potentials with JAX in a local
double-precision context. The test suite checks a finite rigid rotation
with translation, a cylindrical stretch with an independently calculated
volume change, a uniform strain patch across unequal element lengths and
the derivative of virtual work by centered perturbation of a curved,
eccentric, thermally loaded element. Agreement checks the discrete
mechanics. It does not set a permissible pressure.
