# Can polynomial intervals carry the whole shell?

A buckling load can settle before the shape does. On a 100 in barrel,
splitting each panel changed the load by only 0.07%, but reversed the
direction of motion in every other panel. That makes the shape a useful
second test of the discretization.

See [adaptive costs and smooth shells](hp-cost.md) for the comparison
with enriched Fourier. It includes a separate linear barrel check with
independent in-plane slopes at the bonds. The original comparison below
keeps common slopes for both calculations.

This experiment puts polynomials around the entire circumference. It
uses the same [shell energy](../theory/shell-energy.md), equilibrium
iterations, continuation, stability tests and stress recovery as the
rest of Tensyl. The prototype in `benchmarks/hp` adds an angular basis
and a small search over meshes. Run it from the checkout with

```bash
uv run --extra solver python -m benchmarks.hp.study target/hp
```

Open `target/hp/shells.html` in a browser. It contains the solved fields
and runs offline. Drag to orbit, scroll to zoom, and click a point to see
its coordinates and profile. **End** looks down the axis. On a mode,
**Flip sign** reverses the vector and **Relative shape** changes its
display amplitude. Color initially gives the component along the local
normal. A mode has arbitrary sign and scale. Use **fields** for the actual
equilibrium just before the loss of stability. The plotted stresses are
nominal section values.

## Read the first loss along the path

| Drawing | Nonlinear path | Linear prestress | Phase on the path |
|---|---:|---:|---|
| Orthogrid barrel | −2,356.4 kip | −2,505.8 kip | 3 of 6, alternating |
| Ellipsoidal head | −2.7852 MPa | −4.6556 MPa | 0 of 10, repeated |

Negative force shortens the barrel. Negative pressure acts inward.
The linear column uses [one prestress state on the original geometry](../user-guide/stability.md#compare-with-a-linear-buckling-prediction).
For the path column, follow the deformed equilibrium with arc length and
check the tangent in every independent [sector phase](../user-guide/coupled.md#separate-the-sector-phases).
The barrel bifurcates at about 10.482 MN of compression, before the load
turns at 2,372.1 kip. The dome reaches a limit point at about 404 psi
external pressure. A failed pressure increment alone gives no such result.
Here the tangent work changes sign across the turn even though the load
decreases after it.

The record in `checks.json` includes both path samples, rejected steps,
the signed work on each side, residuals and reactions. The linear interval
bounds the numerical search on its retained space. Neither the interval
nor agreement across meshes bounds the strength of hardware.

## What was built

**Barrel.** Set the outside diameter and length to 100 in. Use the
[inward Design 1 section](orthogrid-cylinders.md) from
[Thornburgh and Hilburger, NASA/TM-2010-216876, table 2.1](https://ntrs.nasa.gov/citations/20110004012).
Skin and webs are 0.100 in thick, total height is 1.30 in, stringer
pitch is 3 in and ring pitch is 7 in. The material has \(E=11\) million
psi and \(\nu=0.33\). The skin midsurface radius is 49.95 in. Replace
the grid at [six axial lands](wavelet-lands.md) with 4 in wide, 0.325 in
thick stock flush with the outside. The dimensions of this barrel differ
from the published cylinders.

Clamp the start. Hold the far end planar against radial motion, spin and
rotation while allowing uniform shortening. Each unit of load factor
applies an opposed pair of 1,000 kip axial forces. The pair balances, so
the net axial support reaction is essentially zero. The start section
still transmits 10.482 MN. The rib pitches are large relative to the
computed half waves and the ring pitch is large relative to the radius.
Check the discrete skin bays and ribs before relying on this smeared load.

**Head.** Set the reference radius to 50 in and the uncut depth to
\(0.67\times 50=33.5\) in. Trim the ellipse at radius 24 in. Clamp
the equator and the 48 in opening. Apply −1 MPa per unit factor, with
pressure thrust on the virtual caps. There is no flexible closeout plate.
The axial reactions at the equator and opening are −1.572 and +1.572 MN.

Use the example walls from `benchmarks/wavelet/moving.py` with
\(E=70\) GPa and \(\nu=0.27\). Ten equally spaced 14 mm lands
replace 10 mm sheet with the outside face flush. I used a constant angle
of 0.08 radians, which makes each strip 4 in wide at the equator and
1.92 in wide at the opening. A constant-width strip would be a different
drawing.

Both shells use continuous displacement and slope through each bond,
including the in-plane slopes. That restriction can stiffen a sharp
interface. These are ideal elastic predictions. The study excludes
weld residual stress, geometric imperfections, yielding and local
weld or rib failure.

## Check the shape as well as the load

Each interval has cubic Hermite end values and slopes. Interior functions
are [twice-integrated Legendre polynomials](wavelet-lands.md) with zero
value and slope at both ends. Raising the degree \(p\) adds functions.
Splitting an interval reduces its width \(h\) and creates a new pair of
traces. On a periodic partition the width per scalar displacement is
\(\sum_i(p_i-1)\). One nodal value is replaced by the mean. No positive
Fourier order enters that field. The phase calculation only combines
rotated copies, including the two real partners when needed.

The selector starts with 24 meridian elements. It compares land and panel
degrees (4, 6) and (6, 10) and a degree-six split panel against (8, 14)
and a degree-eight split panel. Splits fall at 1/8 and 7/8 of the clear
panel. Require the same event and phase, relative load change below 0.1%
and squared shape overlap at least 0.99. Compute the overlap on common
meridian nodes and 32 azimuths per sector using all three displacement
components. For a paired phase use the projection onto both partners.

Double the meridian mesh twice, halve the path step from 0.30 to 0.15
and repeat an angular check. Both reported solutions use 96 meridian
elements. The head retained degrees (6, 10). Its final angular change
was 0.0124%. On the barrel, the initial (8, 14) choice gave phase zero
at 2,358.0 kip. **Barrel · coarse** keeps that rejected shape for
comparison. The split panel changed the phase to three. Increasing the
land degree to 10 and the three panel degrees to (9, 10, 9) changed the
load by 0.033% and preserved the shape. The selector also checks the
split mesh at 48 and 144 elements. Going from 96 to 144 changed the
load by 0.000134% and kept phase three. The 192-element trial with 57 columns
in a paired phase exceeded the 1 GiB band estimate. I stopped that
iterative search and used 144 elements to stay within the direct budget.
There is no 192-element result for that split mesh. A remaining
disagreement stops the calculation. This finite list of trials is
specific to these drawings.

The mode display evaluates the polynomial coefficients at 64 azimuths
per sector and marks the closest samples to each land edge. Use the
one-sided fields in the equilibrium views for values at a material change.
The regression tests compare small cyclic calculations against the
complete circle on both drawings.

## Strength of the assembled stage

Use the [common-dome example](../user-guide/stage.md) unchanged, including
its 2 m diameter. The `ascent` case in `src/tensyl/study/examples/stage.yaml`
includes the 0.8 m skirt, two 2 m barrels and three heads of depth 0.5 m.
The two tanks share a single head. Fuel and oxidizer densities are 800 and
1,000 kg/m³, levels are 1.9667 and 3.8 m and absolute ullage pressures
are 200 and 180 kPa. Ambient pressure is 101.325 kPa. Apply 9.80665 m/s²,
dry inertia and a 150 kg mass at the top ring. Clamp the skirt base.

| Recovered quantity | Value | Location |
|---|---:|---|
| Largest tensile rib stress | +35.689 MPa | Inward stringer fiber, skirt at mount |
| Largest compressive rib stress in magnitude | −10.840 MPa | Upper barrel |
| Peak skin von Mises | 15.548 MPa | Inward face of aft head |
| Common head peak von Mises | 12.401 MPa | Common ring |
| Common head differential pressure | −6.727 kPa | Mid-parameter, forward tank minus aft tank |
| Axial support reaction | +90.207 kN | Skirt base |

Use **Stage · ascent** and turn **Cutaway** on to see the common head.
Choose **dome** under **Part**, then **Part only** and **Maximum** for the
selected fiber. The full assembly remains in equilibrium when the other
parts are hidden.

Two degree-four half circles reproduce the axisymmetric solution on
each mesh. The largest change across the part extrema from 480 to 960
elements was 0.474%. Increasing recovery from seven to thirteen samples
per element left those extrema unchanged. At a joint these values are
sensitive to the ideal ring restraint. No material allowables or local
joint model enter this calculation. The symmetric stage load also gives
no evidence about a nonaxisymmetric mode at a closed pole.
