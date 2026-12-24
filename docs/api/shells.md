# Shell analysis API

Use `import tensyl as ts`. Start with a [wall](cells-and-sections.md)
and a [meridian](geometry-and-fields.md#bounded-meridians-and-joined-shells).
Call `assembly.prepare(...)` to make the reusable model. You can
[solve the loaded shape](../user-guide/equilibrium.md), add
[coupled harmonics](../user-guide/coupled.md) or run a
[design population](studies.md) on that mesh.

## Restraints and cases

::: tensyl.shells.loads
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

## Axisymmetric equilibrium

::: tensyl.shells.equilibrium.PreparedAssembly

::: tensyl.shells.solution.Solution

::: tensyl.shells.solution.ShellState

## Coupled Fourier equilibrium

The orders used for the loaded shape can be much lower than the orders
needed for a [buckling check](../user-guide/stability.md). Test the
force imbalance in a wider space when using `fourier`.

::: tensyl.shells.accuracy.Accuracy

::: tensyl.shells.accuracy.Convergence

::: tensyl.shells.lands.Pattern

::: tensyl.shells.lands.Land

::: tensyl.shells.coupled.HarmonicModel

::: tensyl.shells.coupled.HarmonicSolution

::: tensyl.shells.enrichment.Enrichment

## Stress and resolution

::: tensyl.shells.probe.Probe

::: tensyl.shells.probe.Peak

::: tensyl.shells.strength.strength

::: tensyl.shells.resolution.Resolution

## Stability

::: tensyl.shells.stability
    options:
      members:
        - StabilityCheck
        - BucklingResult
        - Mode

::: tensyl.shells._matrix_free.CoupledStability

::: tensyl.shells.cyclic.CyclicStability

::: tensyl.shells._coupled_path.CoupledBuckling

::: tensyl.shells.prestress.LinearBuckling

## Continuation

Use [continuation](../user-guide/continuation.md) to follow a branch
through simple turning points. Test stability along it separately.

::: tensyl.shells.continuation.EquilibriumPath

::: tensyl.shells.continuation.PathPoint

::: tensyl.shells.path_stability.PathBuckling
