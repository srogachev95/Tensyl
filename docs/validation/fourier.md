# Check the angular resolution

A buckling pressure can settle while a stress at the edge of a weld
land still changes. Check the quantities used in the decision. For a
tank under external pressure, start with equilibrium and the first
loss, then check the stresses and the wavelength of the mode.

## Draw the same tank twice

Use the [first tank](../getting-started/first-tank.md). Join the heads
to the barrel once by sharing nodes and once by naming two rigid rings
and a sealed cavity. Keep the same section offsets and meridians.
The free tank has no support to carry thrust. Its two head projections
cancel. A nonzero reaction would change the test.

The regression in `tests/test_shell_equivalence.py` uses these checks.

| Drawing | Comparison |
| --- | --- |
| 160, 320, 480 and 640 elements on the free tank | Compare membrane forces and moments at three stations on each part at 0, +1, +80, −30 and −46 kPa. Check ring balance and the signs of the tangent blocks for orders 0 through 8. |
| External pressure from zero to −80 kPa | Check for order five and a signed pressure near −44.308 kPa on every mesh. Repeat the search with both coordinate layouts. |
| Heated tube with axial force, torque and bending | Repeat with and without three longitudinal lands. Compare station readings and support actions in the same physical coordinates. |
| Free tube carrying unbalanced load | A rigid motion removed to choose a frame cannot carry load. Reject a test that requires such a reaction. |

Run the comparison from the checkout.

```bash
uv run --locked --extra solver pytest tests/test_shell_equivalence.py
```

Both layouts use the same shell energy. Agreement checks placement,
constraints, pressure work and recovery. For independent references use
the [closed-form checks](../user-guide/stability.md#numerical-checks),
[STAGS cylinder comparisons](orthogrid-cylinders.md) and
[pressure and compression comparison](pressurized-cylinder.md).
The short order window above is a regression check. The first tank
example searches through order 80.

## Resolve the governing feature

1. **Check the edges.** The [bonded transition](../user-guide/lands.md#resolve-a-bonded-edge)
   carries a continuous slope. On a taper, the work integral follows
   the physical cuts. The displacement basis uses fixed angular locations
   from the strip ends and midpoint. Check motion separately on a rapidly
   changing radius. A point inside the transition can remain unresolved.
2. **Retest equilibrium.** Widen the angular basis. Check force, work and
   motion. Compare [each requested reading](../user-guide/lands.md#decide-which-readings-have-settled)
   at the same physical station and side. For a peak, check both candidate
   locations and a denser sampling grid.
3. **Search again.** Recheck the load path and perturbation orders.
   A short load step can expose an earlier loss. A mode cluster can
   leave the governing part ambiguous. Neither small mode residuals
   nor small changes between searches bound the error in critical load.
4. **Keep unresolved rows.** The [landed cylinder records](orthogrid-cylinders.md#bonded-edge-functions-on-the-same-meridian)
   include failed motion checks. The [installed stage](stage.md) also
   has a finite angular budget. Preserve the last estimate, tested bound
   and reason for stopping when [ranking designs](../user-guide/design-sweeps.md).

## Measure computation time

Run `uv run --locked --extra solver python benchmarks/shell_paths.py` on
an idle machine. The script prepares the same 160-element drawing two
ways, warms each operation once and reports median times in milliseconds
for 25 solves, nine sweeps of 16 candidates and seven short searches.
Use `--chain-only` to time the ordered assembly alone. Both rows use
banded equations. The second checks the cost of a drawing whose explicit
rigid rings can share nodes. A slipping joint or moving liquid surface
requires a separate [installed calculation](stage.md#timing-and-replay).
