# How many bays fit inside a buckle?

A 4 m long cylinder has the same smeared stiffness in two tests. Under
external pressure the meridional half wave spans about **26 ring bays**.
Under axial compression it spans fewer than **five**. Refining the mesh
resolves the second shape more accurately. The physical grid still has
the same spacing.

Run `uv run --extra solver python docs/examples/scripts/waves.py`.
Use a planar diaphragm at each end of the 2 m radius barrel. Restrain
radial and tangential displacement on both cuts. Hold one end axially.

```python
--8<-- "docs/examples/scripts/waves.py"
```

| Independent load paths | Order | Meridional half wave | Hoop half wave | Pitches per half wave, meridian and hoop |
|---|---:|---:|---:|---:|
| External pressure | 7 | 3.862 m | 0.898 m | 25.7 and 9.0 |
| Axial compression | 10 | 0.696 m | 0.628 m | 4.6 and 6.3 |

The 96 element calculation tested orders 0 through 100. Doubling the
elements and extending the search to order 150 kept both brackets and
changed the estimated meridional half waves by less than 0.002%.
These are numerical results for the ideal elastic shell. Assess the
physical applicability separately. The [default scale warnings](../theory/validity.md)
flag the hoop pitch in both cases and the meridional pitch under compression.
An engineer using the compression result should compare it with a detailed
model spanning the participating bays and check local failure modes.

## Read the shape across parts

`mode.resolution()` and `coupled_check.resolution()` return one record
per named part. A coupled mode includes all trial orders and both phases.
`participation` is the part's fraction of area-integrated squared
displacement. `peak_u` locates the largest sampled angular mean square
on that part when it has a distinct variation. Check participation before
interpreting a short wavelength in the tail of a localized mode.

For a shape \(v\) in axial, radial and azimuthal components and a surface
area norm over one part, Tensyl defines two effective half waves

\[
 L_s=\pi\frac{\|v\|}{\|\partial_s v\|},\qquad
 L_\theta=\pi\frac{\|v\|}{\|r^{-1}\partial_\theta v\|}.
\]

Use the interpolated meridional derivatives and angular orthogonality.
A nonconstant complex harmonic contributes half its squared amplitude
to the angular mean. One order \(n\) on a cylinder gives exactly
\(L_\theta=\pi r/n\). A constant component gives infinite length.
`elements_per_half_wave` uses the meridional derivative multiplied by
the local element length before averaging. Check mesh convergence even
when that count looks large.

These are diagnostics defined for this solver. They measure variations
of components in the moving frame. Near a pole this can include rapid
basis variation. An RMS measure can miss short localized features.
Inspect competing modes and refine load and order coverage independently.

## Compare with the physical spacing

`pitch`, `p_over_R`, `variation` and `p_over_response` each give the
meridional and hoop values in that order. For a mode, `variation` gives
inverse half waves. The curvature ratio in each direction uses the largest
sampled absolute principal curvature in that direction. The height check
uses the larger of the two curvatures.

An orthogrid uses ring pitch along the meridian and stringer pitch around
the hoop. A rib at angle $\theta$ and normal pitch $p$ repeats at
$p/|\sin\theta|$ along the meridian and $p/|\cos\theta|$ along
the hoop. Ignore directions parallel to the rib and take the largest
repeat in each direction. For a supplied section give the two values
as `pitch=(meridional, hoop)` when known. A continuous skin needs no
pitch check.
An imported stiffness of unknown construction keeps the missing inputs
visible in `findings`.

A peak within one meridional pitch of a cut or a step in ABD calls for
a closer look at load introduction. The one-pitch distance is a screening
choice. The actual influence of a boundary can extend farther. Use
`thresholds=ts.SpacingLimits(...)` to change the ratio warnings.
An empty finding list does not establish local strength or stability.

## How fast does the strain change under load?

Call `solution.resolution()` at equilibrium. Use the same
`samples_per_element` and `angles` as in the
[strength envelope](strength.md) for a direct comparison. For the
mechanical resultant vector \(r=(N,M)\) and the positive definite
section tangent \(C=LL^\mathsf T\), Tensyl uses

\[
 a=L^{-1}r,\qquad
 g_s=\frac{\max\|\Delta_s a\|/\Delta s}{\max\|a\|},\qquad
 g_\theta=\frac{\max\|\Delta_\theta a\|/(R\Delta\theta)}{\max\|a\|}.
\]

Each maximum of a rate uses the local interval length, with \(R\) the
local distance to the axis. The norm squared is twice the recoverable
energy density measured from the effective stress-free section state.
This weights extension, bending and twist without comparing unlike
units. It excludes self-equilibrating thermal stresses within the section.
Review the actual ply and member stresses as well.

`variation` returns the two rates. `p_over_response` multiplies each by
its directional pitch. `participation` uses an approximate surface
integral of this squared norm. A zero field has no identified response
length. `strain_jump` compares both values at an element interface in
the same part using the same norm and peak. A large jump calls for
mesh refinement. Changes across a part boundary are kept separate.
This finite sampling can underresolve a sharp gradient. Check
convergence before relying on a small ratio.

## Check the shear stiffness

Sandwich buckling loads are high when the core is flexible because the
shell omits transverse shear. Read `shear_ratio` in the meridional and
hoop directions. For each mode use $k=\pi/L$ with the reported half wave
$L$. For a strain field use the reciprocal variation length directly.
Each ratio is $D_{\rm wave} k^2/S$. The
[wall calculation](../theory/wall.md#shear-from-equilibrium) lets the
neutral surface move before it computes $D_{\rm wave}$.

Either ratio reaching `SpacingLimits.shear` (0.05 by default) adds the
`transverse_shear` finding. A missing ratio means that the wave length
or shear stiffness is unknown. The finding leaves the load unchanged.
