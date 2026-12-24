# Find the most compressed rib

One vessel sees pressure during fill and a lateral load at lower pressure.
Which load case puts the most compression in any rib fiber, and where
does it happen? Run the [example](../examples/scripts/strength.py)
from the checkout with
`uv run --extra solver python docs/examples/scripts/strength.py`.

```python
--8<-- "docs/examples/scripts/strength.py"
```

The side load places the largest sampled compression in the inward
stringer fiber at \(x=3.875\) m and \(210^\circ\). That is just 125 mm
from the cut. The ring pitch is 150 mm. Inspect the load introduction
before using this value in a local check.

| Meridional elements | Orders | Samples per element | Angles | Peak nominal compression | Largest normalized strain jump |
|---:|---|---:|---:|---:|---:|
| 64 | 0 through 3 | 5 | 96 | −233.66 MPa | 0.00751 |
| 128 | 0 through 5 | 7 | 192 | −228.67 MPa | 0.00108 |

Both calculations flag the short meridional strain length and the hoop
pitch relative to curvature. Both locate the strain energy peak near
the cut. The `peak_near_cut` finding applies to the entire part, while
`extreme_near_cut` checks each individual row. The reported
stress peak and energy peak can occupy different stations. The nominal
fiber stress follows the [same section law](prepared-wall.md) as the
equilibrium. An actual junction, local instability and the variation
across a skin bay need separate checks.

## Query a result or a set of cases

`solution.strength()` returns a Polars DataFrame for one case.
`ts.strength(...)` accepts a single result, a case mapping or an iterable
of solutions for the same assembly. Case names must be unique. Retain
`case` when combining load cases to keep each governing location traceable.

- `feature` identifies `section`, `layer` or `member`. The zero-based
  `index` identifies the layer or member even with duplicate labels.
- `quantity` includes signed section force and moment components, layer
  stress components and principal stresses, von Mises stress for isotropic
  layers, and member axial force, bending moment, torque and fiber stress.
  Select the quantity before comparing values. A per-member force has
  different dimensions from a shell line load.
- `extreme` gives `min` or `max`. The first sample wins ties.
  `fiber` and `z` give the physical location relative to the section datum.
  `axes="material"` expresses layer stresses in the local ply frame.
- `part`, `u`, `theta` and `side` replay directly with `at`. Angle is
  in radians. `element` counts from zero within the part. `x` and
  `radius` describe the reference surface. `geometry` records the
  kinematics used in equilibrium.
- `diagnostic` retains missing data and scale warnings through filtering.
  A matrix-only input still returns section resultants. The absence of
  a recoverable feature is recorded. Keep `strain_jump` and the two
  pitch-to-response columns alongside these findings.

## Inspect the sampling

`solution.sample("barrel")` returns a state with leading axes element,
station within the element and angle. The default four evenly spaced
stations include both ends of each element. Adjacent elements share
displacement and first derivatives. Their second derivatives can differ.
Both one-sided curvatures enter the search.

By default the order-zero solution uses one angle. Coupled results sample
at least 32 angles per retained sector and 16 per shortest displacement
wave. The exact pole of a coupled problem is omitted. A half sampling
interval replaces that endpoint. `angles` controls reporting separately
from the angular integration in the nonlinear solve. Refine both along
with the mesh and order range. A sampled maximum can miss an extremum.

## Follow one response through many cases

Define a `Probe` when the location and quantity are known. The same
probe works on both equilibria in the example. A probe follows the
specified parameter and angle, even when the maximum moves elsewhere.

```python
rib = ts.Probe("barrel", "axial_stress", u=0.96875, theta=np.deg2rad(210),
               member="stringer", fiber="inward")
print(rib(pressure), rib(side))
```

Use `axial`, `radial` or `circumferential` for displacement.
`strain11`, `strain22`, `shear12`, `curvature11`, `curvature22` and
`twist12` are total section strains in engineering convention.
`N11`, `N22`, `N12`, `M11`, `M22` and `M12` are mechanical line
resultants. For `sigma11`, `sigma22`, `tau12` or `von_mises` choose
an inward or outward skin fiber. Member `axial_stress` also accepts
the centroid. Choose `side="left"` for the incident element at the
smaller station. The default at an internal node is the right element.

## Ask for strength after an automatic solve

Call `state.strength()` as usual. For an automatic Fourier solution,
Tensyl keeps the preceding element displacements after mapping the
joints and the angular basis used to interpret them. It releases the
previous tangent and factors. Reading the table never solves equilibrium.

Both fields use the same physical reporting grid. `previous` is the
earlier signed extreme, with `previous_u` and `previous_theta` locating
it. `change` compares the extrema. `cross_change` checks both locations
on both fields. `sampling_change` checks denser reporting on the final
field. A peak can move even when its magnitude barely changes.

Read `quality`, `reason` and `action` on each row. A settled reading
passed the angular checks on this mesh. An estimate needs more evidence.
Keep its edge flag and physical validity findings when filtering. An
edge point is never moved into the adjacent panel to make a check pass.
Missing member data stay in `diagnostic`. The comparison cannot recover
a stress from an ABD matrix alone.

When an automatic solve requests a stress that needs an absent skin
drawing or rib profile, that reading is `unavailable`. Inspect its
`diagnostic` for the missing data. The other requested readings still
have independent checks. Calling a stress probe directly on a section
without the required drawing raises a value error.
