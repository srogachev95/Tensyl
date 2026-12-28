# Validation Overview

Tensyl checks the stiffness calculation against plate formulas, independent
implementations of published grid equations, and a retained CalculiX skin
comparison. Each comparison identifies its inputs, reference calculation, and
measured differences.

## Fourier shell checks

Start with [what a wider angular space can establish](fourier.md).
It covers agreement between two representations of the same tank and
the separate checks needed for local stress and stability.

| Quantity | Check |
|---|---|
| Full stage, common dome and pressure tests | [Prescribed liquid levels, cut stiffness and first instability](stage.md) |
| Metric, curvature and pressure work | [Rigid rotation, exact meridians and volume potential](../theory/shell-energy.md) |
| Interface force, torque and moment | [One-sided stretch and shear](../theory/shell-energy.md#tangent-plane-at-a-change-of-section) and [ring reactions](../user-guide/coupled.md#apply-a-load-between-the-ends) |
| Placement and end restraint | [Three orthogrid cylinders with ribs on either face](orthogrid-cylinders.md) |
| Angular refinement | [Fourier plus local polynomials at six weld lands](wavelet-lands.md) |
| Polynomial intervals around the whole shell | [Two buckling shapes and a common-dome stage](hp.md) |
| Ideal stability | [Sphere and cylinder limits](../user-guide/stability.md#numerical-checks) and [a four-mesh tank calculation](../getting-started/first-tank.md) |
| Stress and critical-load derivatives | [Perturbations and independent complete solves](../user-guide/sensitivity.md) |
| False negative from a coarse mesh | [External pressure refinement](../user-guide/design-sweeps.md#a-converged-equilibrium-can-miss-an-unstable-mode) |

These checks address the equations and their numerical solution.
Applicability to a specific physical structure needs independent
evidence about imperfections, spacing, boundary conditions and loads.

## Evidence Available Now

| Comparison | What was compared | Result and evidence |
| --- | --- | --- |
| Plate and laminate formulas | Isotropic stiffness, laminate integration, transformations, and energy | [Library tests](https://github.com/srogachev95/Tensyl/tree/main/tests) and the executable handbook examples |
| Nemeth cell tables | Six straight patterns on either side of the skin, membrane, bending and coupling blocks | [Formula comparison](nemeth-cells.md): agreement to floating-point roundoff |
| SP-8007 elastic constants | Orthogrid and centered/eccentric isogrid barred coefficients | [Reconciliation](sp8007-reconciliation.md): agreement to roundoff with the eccentric isogrid correction |
| CalculiX 2.23 | Skin-only membrane/bending ABD6 extraction | [Solver comparison](calculix-skin.md): relative matrix error 3.79×10⁻⁸ |

The source-equation checks exercise member counts, angles, offsets, section
terms, and coefficient ordering. The CalculiX case compares extracted solver
resultants with the isotropic skin's membrane and bending stiffness.

## How to Read the Evidence

Start with the case definition and the compared quantities. A formula check
shows whether the code reproduces those equations. A solver extraction shows
agreement for the retained mesh, boundary conditions, and imposed modes.
The [artifact directory](https://github.com/srogachev95/Tensyl/tree/main/validation/artifacts/committed) contains the numerical records.

For the skin-only case, `comparison_metrics.json` contains the solver residuals;
`metrics.json` describes the Tensyl target's own matrix checks. The extraction
manifest records the software versions, input hash, command, and raw-output paths.

<span id="evidence-still-planned"></span>
## Limits of the evidence

The archived solver comparison covers six membrane and bending modes
of the skin. The old panel and barrel targets are prescribed calculations.
They establish no independent agreement for a stiffened shell or transverse
shear. The campaign library and its runners have been retired.
