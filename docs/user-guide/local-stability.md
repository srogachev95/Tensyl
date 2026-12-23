# Which bay or rib buckles first?

A skin bay can pull its neighbors into the same wave. The web can bend with
it. Solve for those motions together on the [periodic cell](periodic.md).
The stiffness and initial stresses come from the same skin and web model.
The allowed motion in the stability calculation is wider than the six
displacement fields used to recover the initial stress.

Run `uv run --extra solver python docs/examples/scripts/local_modes.py`.

```python
--8<-- "docs/examples/scripts/local_modes.py"
```

The first sampled multiplier is 2.588 for this drawing, support and mesh.
About 87% of the elastic energy is in the skin, 10% in the stringer and
3% in the ring. The three fractions describe how the plates deform together.
They carry no strength allowables or postbuckling credit.

## Specify the restraint and load path

`support="grid_lines"` holds the normal skin displacement along both sets
of grid lines during the perturbation. The webs and skin rotate together.
This isolates short waves and can exclude a lower instability.
`support="free"` lets the lines move. A free flat cell permits arbitrarily
long waves, so a low factor for a many-bay wave calls for a finite panel
or a [curved shell](stability.md) with the actual end restraints.

To hold an existing state, pass `preload=state` to `prepare_local`.
The solver checks that the preload is subcritical at each requested phase
before looking for a positive increment. A unit increase in the reported
factor adds exactly `increment` to that preload. Use a single state at
a particular station from `solution.at(...)`, or solve the wall directly.
Both states must refer to the same preparation. For a nonlinear vehicle
path, sample the actual equilibria and update the cell state along the path.

## Search neighboring bays

At each pair of phases \(\phi_1,\phi_2\), neighboring displacements and
normal slope traces differ by \(e^{i\phi_j}\) across the corresponding
edge. The components run along axes 1 and 2. Each phase lies in
\([-\pi,\pi]\). `phase_grid(n)` uses `n` samples per full turn and drops
only simultaneous sign reversals. Reversing one phase can change the
answer under shear. The default `phase_grid(4)` has ten samples.

The combined loads above give the following results. Refining the two
plate dimensions and web depth alone would miss the change in wave.

| Spans | Divisions | Phase pairs | Minimum factor | Phase divided by π |
|---|---:|---:|---:|---|
| 10, 6, 3 | 4 | 10 | 2.66085 | 1, 1 |
| 14, 8, 4 | 4 | 10 | 2.65834 | 1, 1 |
| 10, 6, 3 | 8 | 34 | 2.58773 | 0.25, −0.75 |
| 14, 8, 4 | 8 | 34 | 2.58561 | 0.25, −0.75 |
| 14, 8, 4 | 16 | 130 | 2.58561 | 0.25, −0.75 |

Inspect `result.phases` and `result.factors` for competing waves. Use
`phases=result.neighborhood(step=np.pi/16)` in a new search to add a
three by three grid around the winner. Further local refinement gives
2.58469 here. A local refinement cannot rule out an unsampled minimum
elsewhere. A bounded cache on the prepared search retains up to 12 phase
factorizations by default. Set `cache_phases=0` for one pass.

The mode uses physical coordinates on each [plate](periodic.md#read-the-field).
Pass `tile=(i, j)` to inspect adjacent bays and `angle` in radians to
change the common phase. Components are along 1, 2 and outward.
The largest control displacement has unit magnitude. The amplitude is
arbitrary. Infinity with `mode=None` means no positive crossing was found
at the sampled phases.

## What is linearized?

For each plate let \(N\) be its recovered membrane stress integrated
through the plate thickness. The geometric stiffness uses

\[
 v^*Gv=\int\left[N_{aa}|v_{,a}|^2+
 2N_{ab}\operatorname{Re}(v_{,a}^*\cdot v_{,b})+N_{bb}|v_{,b}|^2\right]\,dS
\]

summed over the three plates, using all displacement components. With
\(Z_\phi\) the boundary reduction for a given wave, solve

\[
 -Z_\phi^*G_{\rm inc} Z_\phi v =
 \mu\, Z_\phi^*(K+G_{\rm pre})Z_\phi v.
\]

The reciprocal of the largest positive \(\mu\) is the first positive
multiplier in that space. Compression is negative. The reported residual
is the unbalanced force norm divided by the norm of the left restoring
force at that multiplier. See [Zhang and colleagues, 2021](https://doi.org/10.1002/nme.6802)
for the periodic stability approach. This particular flat plate model
omits bending-moment geometric stiffness, local follower effects, local
large deflections, yielding and imperfections. Include the separate
crippling, manufacturing and empirical checks required by your application.

`tests/test_local_stability.py` checks a simply supported square against
\(N_{\rm cr}=4\pi^2D/b^2\) from the double-sine solution. It also compares
a complex phase to a dense generalized eigensolve using a singular value
decomposition of the constraints, checks displacement continuity through
a tile boundary and verifies the shift under proportional preload.
