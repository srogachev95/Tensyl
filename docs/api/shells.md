# Shell analysis API

Use `import tensyl as ts`. Start with a [wall](cells-and-sections.md)
and a [meridian](geometry.md#bounded-meridians-and-joined-shells).
Call `assembly.prepare(...)` to make the reusable model. You can
[solve the loaded shape](../user-guide/equilibrium.md), add
[coupled harmonics](../user-guide/coupled.md) or run a
[design population](studies.md) on that mesh.

Use `ts.shells.Model` and `ts.shells.Solution` for type annotations.
The same module exports the results of stability and continuation,
including `ts.shells.CoupledBuckling`, `ts.shells.StageStability`
and `ts.shells.Capability`. Accessing a solver type loads its dependencies.

## Restraints and cases

::: tensyl.shells.drawing.loads
    options:
      members:
        - Edge
        - Joint
        - Case
        - RingLoad
        - BendingMoment
        - LateralForce
        - Torque
        - RingReaction
        - ConvergenceError

## Equilibrium

::: tensyl.shells.Model

::: tensyl.shells.Solution

::: tensyl.shells.ShellState

## Coupled Fourier equilibrium

The orders used for the loaded shape can be much lower than the orders
needed for a [buckling check](../user-guide/stability.md). Test the
force imbalance in a wider space when using `fourier`.

::: tensyl.shells.Accuracy

::: tensyl.shells.Convergence

::: tensyl.shells.Evidence

### Analysis outcomes

The string value of `ts.Status` is the value written to a study file.
Each refinement level keeps its own `Evidence`. Read `estimate`,
`bound` and `bracket` separately. A missing estimate can accompany a
successful test to a prescribed load.

| Outcome | Meaning |
| --- | --- |
| `resolved_on_mesh` | The specified Fourier checks passed on this meridional mesh. |
| `order_limit` | The available angular space did not establish convergence. |
| `solver_limit` | A wider solve failed. The last successful state remains available. |
| `spectrum` | A stability ratio or reciprocal multiplier was measured. |
| `positive` | All tested tangent blocks were positive. |
| `nonpositive` | At least one tested tangent block lost positivity. |
| `unresolved_follower` | A nonsymmetric tangent precludes a positivity verdict. |
| `unresolved` | The test could not establish a loss or bound. |
| `unresolved_mode` | The mode iteration did not resolve the sign. |
| `unresolved_sign` | The reciprocal multiplier has uncertain sign. |
| `unresolved_equilibrium` | The prestress or wider force balance failed its check. |
| `unresolved_harmonics` | Harmonic refinement did not establish the requested stability result. |
| `unresolved_output` | A requested reading failed its numerical check. |
| `bracketed` | A loss lies between the reported stable and unstable samples. |
| `no_loss_sampled` | No loss was detected up to the last accepted sample. |
| `tested_bound` | The requested signed hardware test limit was reached without a detected loss. |
| `invalid_inventory` | The prescribed liquid level does not cut a valid cavity. |
| `unstable_preload` | The starting preload failed the tangent check. |
| `instability` | A loss was detected along the nonlinear test path. |
| `static_divergence` | A static singularity was detected with a nonsymmetric tangent. |
| `turning_point` | A fold was detected on the traced path. |
| `linear_estimate` | A linearized hardware test gave a prediction. |
| `no_estimate` | The linearized test produced no admissible prediction. |
| `predicted` | A positive frozen-resultant multiplier was estimated. |
| `no_positive_multiplier` | The tested field yielded no positive multiplier. |
| `step_limit` | The prescribed number of increments was taken. |
| `turn_limit` | The requested number of turning points was reached. |
| `step_too_small` | The corrector needed a step below the minimum. |
| `incomplete_path` | The trace ended before a conclusion could be drawn. |
| `balanced` | The residual and requested readings passed the enrichment checks. |
| `solve_failed` | The added harmonics could not be equilibrated. |
| `computed` | The requested state was computed. |
| `invalid` | A candidate or its input is invalid. |
| `error` | The candidate calculation failed. |
| `unchecked` | No comparison is available. |
| `resolved` | The requested quantity met its comparison criterion. |
| `missing` | The requested feature or reading was unavailable. |
| `equilibrium` | Force balance or correction work needs attention. |
| `changing` | The requested reading is still changing. |
| `edge_transition` | The reading is near a region transition. |
| `peak_switch` | The governing location changed. |
| `pending` | The sizing decision requires another comparison. |
| `verified` | The configured sizing criteria were satisfied. |
| `failed` | A sizing criterion was violated. |


::: tensyl.shells.drawing.lands.Pattern

::: tensyl.shells.drawing.lands.Land

::: tensyl.shells.Enrichment

## Stress and resolution

::: tensyl.shells.results.probe.Probe

::: tensyl.shells.results.probe.Peak

::: tensyl.shells.results.strength.strength

::: tensyl.shells.Resolution

## Stability

::: tensyl.shells.analysis.stability
    options:
      members:
        - StabilityCheck
        - BucklingResult
        - Mode

::: tensyl.shells.CoupledStability

::: tensyl.shells.CyclicStability

::: tensyl.shells.CoupledBuckling

::: tensyl.shells.LinearBuckling

## Continuation

Use [continuation](../user-guide/continuation.md) to follow a branch
through simple turning points. Test stability along it separately.

::: tensyl.shells.EquilibriumPath

::: tensyl.shells.PathPoint

::: tensyl.shells.PathBuckling
