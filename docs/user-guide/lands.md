# Longitudinal lands

A thicker strip between panels can carry more axial force than the surrounding
skin. A weld land can also have much less bending stiffness than the ribs it
replaces. Keep the land section and its angular extent explicit. The ribs in
the acreage retain their usual smeared stiffness.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(70e9, 0.33, density=2700)
skin = ts.prepare(ts.Skin(thickness=0.002, material=metal))
seam = ts.prepare(ts.Skin(thickness=0.004, material=metal, offset=-0.001))
tube = ts.Shell(surface=ts.Cylinder(1.5, 4.0), section=skin, elements=48)
bands = ts.Land(section=seam, count=10, width=0.075)
print(bands.area(tube), bands.mass(tube))
```

The ten lands occupy 3 m². `mass(tube)` counts the complete shell with
that much acreage **replaced** by the land section. Both the mass and
pressure geometry use the common reference radius. The negative
[offset](prepared-wall.md#keep-a-plate-face-flush-at-a-thickness-step)
keeps the outer surfaces flush.

Place the first center at `angle` in radians. The others follow at
\(2\pi/\mathrm{count}\). Choose either a fixed arc `width`, with included
angle \(w/r\) on every ring, or a fixed `span` in radians. The distinction
matters on heads, cones and circular transitions. `bands.aperture(radius)`
returns the included angle. `bands.contains(radius, theta)` broadcasts over
positions and counts both boundary lines as part of the land.

Terminate fixed-width lands before they overlap at small radii. A polar
fitting or a uniform crown belongs on a separate part. The check includes
an interior radius minimum of a concave circular transition.

## Solve with the land and acreage together

Continue the drawing above. Keep both ends clamped for this numerical
exercise. You can change the supports and attach further parts in
[the same assembly](assembly.md).

```python
edge = ts.Edge.clamped()
base = ts.Assembly({"tube": tube}).prepare(start=edge, end=edge)
model = base.fourier(orders=range(0, 81, 10), lands={"tube": bands})
load = ts.Case(name="fill", pressure=50000, caps=True)
state = model.solve(load)
print(model.mass, state.residual)
a = state.at("tube", u=0.5, theta=0.025)
b = state.at("tube", u=0.5, theta=0.025, region="acreage")
print(a.membrane_force, b.membrane_force)
```

Specify one family per named part. `base` is the uniform model.
`model.mass` includes the changes to the acreage. A vector query must
share one section. Split mixed stations with `bands.contains`. At a
boundary the displacement field is continuous. Evaluate its two
constitutive limits separately. A sharp edge can require much higher
orders for curvature than for displacement.

### Integrate the physical boundary

For each meridional integration point, let \(W_a\) and \(W_l\) be the
acreage and land strain energies including prescribed thermal strains.
On the retained sector \(S\) use

\[
\int_S W_a\,d\theta+
\sum_j\int_{\theta_j-\beta/2}^{\theta_j+\beta/2}
(W_l-W_a)\,d\theta .
\]

Here \(\beta=w/r\) or the given span. This is exactly the piecewise
integral before discretization. Integrate the first term on the ordinary
[angular grid](coupled.md), and the differences with Gauss–Legendre
quadrature. Count [pressure work](../theory/shell-energy.md) once on the
common reference. The wall changes at the drawn edges regardless of the
displacement orders. The same integrals enter equilibrium, Newton steps
and the action of the loaded tangent. This construction implements the
distinction between smeared acreage and a separate land used in
[Thornburgh and Hilburger (2010), section 2](https://ntrs.nasa.gov/citations/20110004012).

For a highest retained order \(n\), a membrane energy product can reach
order \(4n\), or phase \(2n\beta\) on the mapped half interval. The initial
Gauss count is \(8+\lceil 2n\max\beta\rceil\) per band. This numerical
choice gives margin for integrating smooth trigonometric terms. Test
convergence independently with `Land(quadrature=...)` to raise the minimum.
The curvature terms are nonpolynomial. Tests compare closed-form angular
moments on a cone, rotated load responses, differentiated residuals,
and full-circle work for nonsymmetric perturbations.

### What the sector excludes

Ten identical bands admit the displayed orders under uniform pressure.
A lateral load or different band counts elsewhere can require a larger
sector. The greatest common divisor of the retained orders must divide
every land count. Always test additional orders. A new order that breaks
cyclic symmetry can buckle even when it is absent in the equilibrium.

The stability quotient uses the **uniform acreage** unloaded elastic
energy as its positive metric. Its sign tests the tangent with lands.
Its magnitude depends on the chosen metric. A check that adds only
symmetry-breaking orders can have a tiny equilibrium residual by symmetry.
Also add higher multiples of the land count to test the equilibrium basis
itself. The reported modal pitch comparisons use the acreage drawing.
They do not establish resolution at a land.

For a zero-Poisson cylinder with two centered gauges in a two-to-one
ratio under prescribed shortening, both regions have identical axial
strain and a two-to-one ratio of line loads. The end reaction follows
from the integrated cross-sectional area and the derivative of the Green
strain. This is a useful exact test. Once offsets, lateral strain,
pressure or changing radius enter, solve for the actual load sharing.
