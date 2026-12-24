# Compression with held internal pressure

For the inward ribs in this example, the updated Fourier solution with
free edge rotations differs from the uniform-wave comparison by less
than 1.5% at all nine pressures. Reflect the ribs and the difference
reaches 18%. The end rotation is then especially consequential. Keep
the load datum, end restraint and section placement in the comparison.

Run `uv run --extra solver python benchmarks/pressurized_cylinder.py --refine`.

## Which load is being compared?

The drawing uses the dimensions from [Hilburger, AIAA 2018-1697, section V,
Table 4](https://doi.org/10.2514/6.2018-1697). Take the reference radius
as 165 in and the length as 330 in. The skin is 0.197 in and the total
height is 2.803 in. Count the skin once. The clear blade height is
2.606 in. Both webs are 0.350 in wide. Stringers are spaced 8.7 in apart,
rings 18 in. Take E = 10.6 million psi and ν = 0.33. The reflected
outward wall, pressures and end fixtures below are additional test cases.

For the uniform-wave calculation use [Graham, NASA TM-108399 (1993),
section II.A.1](https://ntrs.nasa.gov/citations/19930013915). Set
\(\alpha=m\pi/L\) and \(\beta=n/R\). Form the three-amplitude
stiffness from \(H^T C H\) with the smeared ABD matrix \(C\) and

\[
H=\begin{bmatrix}
\alpha&0&0\\0&\beta&1/R\\\beta&\alpha&0\\
0&0&\alpha^2\\0&0&\beta^2\\0&0&2\alpha\beta
\end{bmatrix}.
\]

For this aligned wall the terms with unlike phases have zero coupling.
Minimize over the first two amplitudes at unit radial amplitude to
obtain \(k\). Search \(m=1,\ldots,80\), \(n=4,\ldots,80\).
The external compressive line load, a positive magnitude, is

\[
q_\mathrm{ext}=\min_{m,n} \frac{k+pR\beta^2}{\alpha^2}
                   + \frac{pR}{2}.
\]

The last term converts net compression to external compression for
sealed ends. It is 1,650 lbf/in at 20 psi. The nominal hoop tension
also changes the minimizer. This calculation reproduces the pressure
coupled vsize comparison at revision `1b10cdd` with Tensyl 0.3.1,
`knockdown="none"`, within 0.001 lbf/in on the regression cases.
The script uses the restricted trial energy directly and has no
dependency on the sizing library.

For the updated solution constrain radial and circumferential motion at
both cuts. Fix one end axially and let the other move as a plane. Vary
only the meridional rotation restraint. Equilibrate the sealed pressure
first. Add compression while keeping pressure fixed. Report the applied
compression divided by \(2\pi R\). The variation of the cavity volume
already supplies end thrust. Adding \(pR/2\) a second time here would
overstate the capacity.

## Results in lbf/in

Each entry is the externally applied line load followed by the hoop
order in parentheses. These are elastic stability comparisons. No
empirical stabilization fit or knockdown is applied.

| Ribs | psi | Restricted waves | Free rotation | Fixed rotation |
|---|---:|---:|---:|---:|
| Inward | 0 | 13,093 (8) | 13,150 (8) | 13,463 (8) |
| Inward | 10 | 15,925 (8) | 15,740 (8) | 16,284 (8) |
| Inward | 20 | 18,462 (8) | 18,317 (8) | 18,699 (8) |
| Inward | 40 | 22,656 (8) | 22,399 (8) | 22,876 (8) |
| Inward | 60 | 26,393 (7) | 26,185 (7) | 26,468 (7) |
| Inward | 80 | 29,734 (7) | 29,491 (7) | 29,759 (7) |
| Outward | 0 | 20,718 (8) | 17,322 (8) | 20,008 (8) |
| Outward | 10 | 23,641 (8) | 19,387 (7) | 22,646 (8) |
| Outward | 20 | 25,460 (7) | 20,941 (7) | 24,451 (7) |
| Outward | 40 | 27,974 (4) | 23,586 (7) | 27,183 (7) |
| Outward | 60 | 29,958 (4) | 25,837 (6) | 29,369 (6) |
| Outward | 80 | 31,942 (4) | 27,956 (5) | 31,386 (6) |

The script also runs 5, 30 and 50 psi. Doubling the mesh from 100 to
200 elements while extending the order search from 0–80 to 0–160 changes
the displayed Fourier loads by less than 0.3 lbf/in. The outward wave
calculation hits its lower order boundary at 40 psi. A boundary hit is
a reason to examine the search space.

At 20 psi with outward ribs, both Fourier shapes have order seven.
On the 200-element mesh, 61% of the sum of squared nodal radial amplitudes
lies in the two end fifths with rotation free, versus 12% with rotation
fixed. The single axial wave assumed in the comparator cannot follow
that redistribution. The models also differ in pressure variation,
kinematics and allowed meridional shapes, so the entire discrepancy
cannot be attributed to rotation.

The [six-land comparison](orthogrid-cylinders.md) is a different
cylinder. Neither example establishes a factor for imperfections or
a local strength limit. The present clear-height comparator itself gives
13,093 lbf/in at zero pressure, below the published classical line load
of 14,314 lbf/in. Retain the distinction between that datum, any
recomputed ideal load and the reference used to calibrate a knockdown.
Check strain, material limits and the number of pitches per wave before
using any of these high loads.
