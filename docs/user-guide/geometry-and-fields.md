# Geometry and stiffness fields

This page covers migration from 0.4.0. The development version uses
[bounded meridians](geometry.md) and [prepared walls](prepared-wall.md).

## Built-in surfaces

Use a cylinder with a length, a cone, a circular arc or a head.
Use a plate section directly for a flat stiffness calculation.

## What changes when you choose a surface

The meridian coordinate runs from zero to one on each part. Convert a
distance along a cylinder to a fraction by dividing by its length. On a
head, check which end carries the pole before transferring stations.

## Constant stiffness field

Give the shell a prepared section. Use the same object on other parts
that have the same wall and reference surface.

## Surface recipes

See the [joined tank](../getting-started/first-tank.md) and
[local replacement walls](lands.md) for examples.

## Stiffness atlas

You can still [read a saved grid](../examples/sampled-stiffness-atlas.md).
Keep the original coordinates with the samples.

## Choosing a response length

Compare pitch with a physical length for the response you are checking.
See [grid spacing and wavelength](resolution.md).
