# Shell analysis API

Use `import tensyl as ts`. Start with a [wall](cells-and-sections.md)
and a [meridian](geometry.md#bounded-meridians-and-joined-shells).
Call `assembly.prepare(...)` to make the reusable model. You can
[solve the loaded shape](../user-guide/equilibrium.md), add
[coupled harmonics](../user-guide/coupled.md) or run a
[design population](studies.md) on that mesh.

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

## Axisymmetric equilibrium

::: tensyl.shells.analysis.equilibrium.PreparedAssembly

::: tensyl.shells.results.solution.Solution

::: tensyl.shells.results.solution.ShellState

## Coupled Fourier equilibrium

The orders used for the loaded shape can be much lower than the orders
needed for a [buckling check](../user-guide/stability.md). Test the
force imbalance in a wider space when using `fourier`.

::: tensyl.shells.analysis.accuracy.Accuracy

::: tensyl.shells.analysis.accuracy.Convergence

::: tensyl.shells.drawing.lands.Pattern

::: tensyl.shells.drawing.lands.Land

::: tensyl.shells.analysis.coupled.HarmonicModel

::: tensyl.shells.analysis.coupled.HarmonicSolution

::: tensyl.shells.analysis.enrichment.Enrichment

## Stress and resolution

::: tensyl.shells.results.probe.Probe

::: tensyl.shells.results.probe.Peak

::: tensyl.shells.results.strength.strength

::: tensyl.shells.results.resolution.Resolution

## Stability

::: tensyl.shells.analysis.stability
    options:
      members:
        - StabilityCheck
        - BucklingResult
        - Mode

::: tensyl.shells.analysis._matrix_free.CoupledStability

::: tensyl.shells.analysis.cyclic.CyclicStability

::: tensyl.shells.analysis._coupled_path.CoupledBuckling

::: tensyl.shells.analysis.prestress.LinearBuckling

## Continuation

Use [continuation](../user-guide/continuation.md) to follow a branch
through simple turning points. Test stability along it separately.

::: tensyl.shells.analysis.continuation.EquilibriumPath

::: tensyl.shells.analysis.continuation.PathPoint

::: tensyl.shells.analysis.path_stability.PathBuckling
