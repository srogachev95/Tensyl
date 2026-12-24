# Where a uniform orthogrid agrees with STAGS

Moving the ribs through the skin changes the sign of membrane–bending
coupling. It barely affects axial stiffness. Can a smeared Fourier wall
still reproduce the large change in buckling load? Use the **uniform**
cylinders in [Thornburgh and Hilburger, NASA/TM-2010-216876 (2010), section 2,
Table 2.1 and section 6, Table 6.2](https://ntrs.nasa.gov/citations/20110004012).
The report gives linear STAGS predictions for both rib placements and
also studies detailed features that the uniform model cannot see.

Run `uv run --extra solver python benchmarks/orthogrid_cylinders.py` from
the checkout. The regression tests use the same script. It reproduces the
source units of inches, lbf and psi, with compression magnitudes in kip.

## Hold the skin outer radius fixed

The skin outer radius is 108 in, the length 162 in, E = 11 million psi and
ν = 0.33. Set the reference radius to 108 − t/2 for **both** placements.
Height includes skin. Stringer and ring web thicknesses equal t for this
set. In the order (t, H, ring pitch, stringer pitch) the drawings are
(0.10, 1.30, 7, 3), (0.14, 1.50, 7, 4) and (0.06, 0.70, 9, 3).
Clamp the first cut and hold the other against rotation, radial motion
and spin while allowing a uniform shortening. At zero pressure
`caps=True` keeps the loaded end planar without adding thrust.
Search orders zero through 60 on a 90-element meridian.

For Design 1 the axial stiffness \(A_{11}\) is 1.67443 million lbf/in
and \(D_{11}-B_{11}^2/A_{11}\) is 190,879 lbf in. Both agree with the
rounded values in section 2 of the report. Reflection changes the sign of B,
including the axial bending induced by end compression.

## Separate two stability calculations

The benchmark constructs a fixed-reference pencil by order as a check on
[the coupled implementation](../user-guide/stability.md#compare-with-a-linear-buckling-prediction). Compute the
linear pre-stress \(S_1=(N_1,M_1)\) for one load increment and hold the
strain variations at the reference geometry. With \(\eta\) denoting the
six [shell measures](../theory/shell-energy.md), the trial work is

\[
v^T(K_0+\lambda G)v
=\int \delta\eta_0^T C\,\delta\eta_0
 + \lambda S_1^T\delta^2\eta_0 \; dA .
\]

No pressure, interfaces or changing supports enter this pencil. It shares
the element energy derivatives with the solver. The external evidence is
the published STAGS prediction. The **updated** column uses ordinary
`model.buckling`, resolving nonlinear equilibrium and forming its tangent
at each load. This difference matters even for elastic material.

| Design | Ribs | Published linear | Fixed reference | Updated | Updated order |
|---|---|---:|---:|---:|---:|
| 1 | Inward | 3034 | 3024.7 | 3024.5 | 10 |
| 1 | Outward | 4429 | 4418.6 | 4269.7 | 10 |
| 2 | Inward | 4898 | 4886.0 | 4921.5 | 10 |
| 2 | Outward | 7079 | 7062.8 | 6806.9 | 10 |
| 3 | Inward | 698 | 690.7 | 691.8 | 16 |
| 3 | Outward | 932 | 921.9 | 908.9 | 16 |

The largest fixed-reference difference is 1.1%. The updated predictions
differ by up to 0.9% for inward ribs and 3.9% for outward ribs. Doubling
the meridional count to 180 preserves all six updated orders and the
displayed loads. Agreement with these computed examples establishes no
test correlation or knockdown.

### A change in mode can cost very little load

Figure 2.2a of the report shows four axial half waves at order ten for
inward Design 1. A separate dense generalized eigensolve of the reference
pencil at order ten gives four lobes at 3024.695 kip and three at
3027.770 kip. The updated tangent selects three at onset. Lobe counts
here use the dominant radial phase after excluding values smaller than
0.1% of peak. Keep the close pair when evaluating sensitivities.

### End restraint and local details

For Design 1 the updated loads drop to 2919.3 and 3729.8 kip when the two
end rotations are released. With rotations held, replacing 2 in at each
end with flush 0.325 in solid bands gives 3012.6 and 4144.1 kip. This
controlled change isolates the end bands. Section 5 of the report also
includes six longitudinal lands and explicitly positioned stiffeners.
Its detailed inward result is 2487 kip. Treating the end-band-only result
as a prediction for that different drawing would be unconservative.

[Pitch checks](../user-guide/resolution.md) flag all six uniform modes.
In Design 3 the meridional pitch reaches about 30% of the effective half
wave. Sections 5.1 and 5.2 of the report show why individual rib placement
and inter-ring buckling at a land require separate evidence. A uniform
stiffness cannot distinguish these details. Check local strength,
crippling, imperfections and discrete load transfer before design use.
