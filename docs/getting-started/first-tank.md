# Start with a tank

The same barrel has to carry a fill load and survive an external pressure
difference. Use a smooth joined shell to keep the heads in both calculations.
The [installation instructions](installation.md) cover the solver extra.

## Run the calculation

In the checkout, run `uv run --locked --extra solver python docs/examples/scripts/tank.py`.
The first solve for a new mesh shape includes compilation. The drawing uses
metres, pascals and kg/m³. Both ends are poles, so the pressure does its
own thrust work. The external case starts from zero. To unload the fill
case instead, specify a preload and an increment.

```python
--8<-- "docs/examples/scripts/tank.py"
```

## Check the numbers

| Reading | Approximate value | Independent check or interpretation |
|---|---:|---|
| Mass on the reference surface | 516.74 kg | Add a sphere of sheet to the barrel area times the flat grid mass. Count blade crossings once. |
| Barrel hoop force at the center | 120.15 kN/m | The membrane estimate \(pR\) gives 120 kN/m. |
| Barrel axial force at the center | 60.07 kN/m | A closed thin cylinder gives \(pR/2\) on the undeformed radius. |
| Inward stringer tip at midspan | 10.08 MPa | Positive is tension. This is a nominal fiber stress from the shell strain and curvature. |
| Largest sampled skin von Mises stress | 46.97 MPa | Use the row in `peaks` to reproduce the location and face. Refine the sampling and mesh. |
| First observed instability under external pressure | 44.31 kPa | Five waves around the barrel. This is the ideal elastic pressure before any empirical reductions. |

The first two force checks use equilibrium of a half cylinder and an end
disk, respectively. The solved forces are work conjugate to Green strain.
Compare their trend with the membrane estimate at low pressure. To inspect
how the stiffeners participate, compare `center.load_split().skin`,
`center.load_split().members` and `center.load_split().total`.

The [same tank with explicit rings](../validation/fourier.md) checks the
pressure sign, free equilibrium and five-wave loss on four meshes.

## Check what the smeared calculation can resolve

The order-five mode puts about 99.5% of the area integral of squared
displacement on the barrel. The hoop half wavelength there is
\(\pi R/5=0.9425\) m. The 100 mm stringer pitch is about 10.6% of
that length. The supplied thresholds flag the hoop pitch relative to
both the radius and the half wavelength. This is a reason to verify the
critical design with resolved features. Neither the pressure search nor
the stringer stress gives a local buckling or crippling margin.

```python
for factor in (2, 3, 4):
    fine = tank.refine(factor)
    result = fine.buckling(vacuum, orders=range(161), tolerance=1e-8)
    print(result.lower, result.upper, result.max_residual, result.order)
```

On 160, 320, 480 and 640 meridional elements the observed pressure
magnitude lies between 44.307 and 44.309 kPa, to the shown rounding.
The first three calculations use the signed band work directly. The
640-element calculation also checks the work at the integration points.
The shortest elements in this example make a relative equilibrium
tolerance of \(10^{-10}\) unreliable on the finer meshes. With the
shown \(10^{-8}\) tolerance the accepted states on each mesh met the
specified force and correction criteria. The pressure bracket has a
separate relative tolerance of \(10^{-4}\). Read the
[search diagnostics](../user-guide/stability.md#choose-two-tolerances)
before changing either.

Next try [bending](../user-guide/coupled.md), [stress envelopes](../user-guide/strength.md)
or [a design population](../user-guide/design-sweeps.md). The
[section calculator](../user-guide/prepared-wall.md) is independently usable.
