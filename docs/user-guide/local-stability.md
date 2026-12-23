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

## Screen many loads on the same drawing

If hundreds of cases use one wall, build a smaller problem for each phase.
Keep the same wall, mesh, preload and support throughout. Start with the
`section` in the example above.

```python
local = section.prepare_local(support="grid_lines", phases=ts.phase_grid(4))
reduced = local.reduce(modes=5)
loads = [[-100_000, -30_000, 25_000], [-60_000, -60_000, 50_000]]
states = section.solve(membrane_force=loads, curvature=[0, 0, 0])
screen = reduced.screen(states)
row = int(np.argmin(screen.factors))
check = screen.audit(row)
print(check.estimate, check.direct.factor, check.relative_excess, check.residual)
```

`states.shape` has the case and station axes. Indexing `states[row]` picks
one state and retains all components, the wall and, for shell results,
the coordinates. `screen.factors` and `screen.phase_indices` follow those
same axes. For a multidimensional result pass an index tuple to `audit`.
Index −1 and factor infinity mean that the chosen subspace found no
positive root. Use `chunk_size` to bound the number of simultaneous
dense matrices.

The default directions are axial, hoop and equal biaxial compression,
plus each sign of shear at zero curvature. Supply `local.reduce(training,
modes=5)` with a batch of your own states to include, for example, pressure
or bending. Tensyl solves each phase for the leading modes of each training
direction, drops dependent vectors and orthonormalizes the remaining
columns \(V\) in the preloaded stiffness. If \(\eta\) is the mechanical
state including optional bay pressure, the projected matrix is

\[
 H(\eta)=\sum_j \eta_j V^* Z_\phi^* (-G_j) Z_\phi V.
\]

Its largest positive eigenvalue gives a reciprocal factor. Restricting
the displacement space can only increase the first positive factor
for the same stable preload and discrete phases, up to numerical error.
Even a small residual cannot exclude a missed lower mode. Recheck
governing rows and a sample away from them, then refine the full model.
`audit` repeats every phase on the full cell, reports the relative excess
of the estimate and evaluates the omitted force in the full equations
at the winning reduced vector. Include the missed directions in training
if the error matters.

Run `uv run --extra solver python benchmarks/local_loads.py` to reproduce
the timing study. The 9, 5, 3 span wall with ten phase pairs retained 25
vectors per phase. On an Apple M5 Pro with Python 3.12.13, NumPy 2.5.1
and SciPy 1.18.1, building the bases and factors took 516 ms after cell
preparation. Eight independent load directions took 313 ms directly with
the factors already built. Warm screening took 1.03 ms for eight cases
and 115 ms for 1,024 cases, medians of five runs. The largest relative
excess for the eight checks was 0.0301% or less, with relative omitted
force 0.0532 at that row. These measurements apply to this drawing and
load study. A different drawing requires a new basis.
