# Nemeth Cell Verification

## What Was Checked

The test compares the membrane, coupling and bending blocks for
straight ribs inside and outside a sheet. The independent reference
uses the line force and moment equations of [Nemeth (2011)](../references.md),
NASA/TP-2011-216882, equations 30–39.

## How Cell Dimensions Are Named

Pitch is measured across a family, perpendicular to the ribs. Its
reciprocal gives member length per panel area.

## Available Patterns

The tests include an inclined family, orthogrid, equilateral grid,
mirrored diagonals with an axial family and two densities of bracing.
The [layer drawing](../user-guide/prepared-wall.md) specifies the actual
directions. Hexagons and stars with terminating ribs require different
joint kinematics.

## Viewing Any Named Cell

Inspect `wall.layers` for the ribs and `wall.faces` for their depths.
The former named-cell gallery has been retired.

## How the Numerical Check Works

For each rib, the test computes the axial extension of its centroid
and adds its axial energy, centroidal bending and torsion per unit width.
The library integrates through the web depth. Testing both sides of
the sheet checks the sign of the first moment.

## Results

All twelve cases agree within relative tolerance $10^{-12}$ and absolute
tolerance $10^{-10}$ in the test units. Reproduce the check with
`uv run pytest tests/test_validation_nemeth.py`.

## What This Result Means

The comparison checks the [strip equations](../theory/wall.md) under
the same assumed kinematics. It cannot establish a local failure load.

## Advanced Mechanics Notes

The reference neglects in-plane member bending under uniform strain.
A member axis remains straight. The [transverse shear check](../theory/wall.md#shear-from-equilibrium)
uses an independent wave calculation.
