# Size the heads and the barrel together

Which changes actually reduce mass under two pressure cases? Start from
the [joined tank](../getting-started/first-tank.md). The head gauge,
barrel gauge, blade height and counts all affect the same equilibrium.
On this example the lightest stock drawing to clear the load screens
weighs **439.11 kg**. Its governing mode has only 8.4 stringer pitches
per hoop half wave. Investigating that warning changes which drawing we
would take forward.

Run the [sizing script](../examples/scripts/sizing.py) from the checkout.

```bash
uv run --locked --extra solver python docs/examples/scripts/sizing.py --output /tmp/tensyl-stock
```

Open `stock.html` to inspect the pressure fields and governing shape.
`stock.parquet` holds the entire population, including excluded rows.
`iterations.csv` holds the continuous design evaluations. In the latter
table the three design variables are in mm, mass in kg and peak stress in
Pa. The optimizer uses mm to keep the variables of similar size.

## Set drawing and loading assumptions explicitly

This is a worked example. All shop limits, load magnitudes and thresholds
are illustrative. They have no material or manufacturing qualification.

- Use two identical hemispherical heads of radius 1.5 m, with one shared
  gauge from 2 to 3.5 mm in steps of 0.5 mm. The 4 m cylinder has 1.6 to
  2.4 mm skin in steps of 0.2 mm. Stock depth, **including** skin, comes
  in 18, 21, 24, 27 and 30 mm. Both inward webs are 2 mm wide.
- Use 84, 132, 168, 204 or 240 stringers, distributed evenly among six
  panels. Use 22, 26, 30 or 34 meridional bays along the barrel. Compute
  the two pitches from circumference and length. The stock model has
  uniform smeared acreage. Add [physical lands](lands.md) separately
  if the assembly has them.
- Limit depth below the skin to 14 web widths. Keep head gauge and
  barrel skin within 1 mm. Count the web intersections once in mass.
- Apply +180 kPa proof pressure. Separately apply −42 kPa times a
  load factor of 1.10. For each case require a positive tangent at
  the applied load in orders 0–80 and a sampled stress magnitude at
  most 105 MPa. Check both skin faces of every part in von Mises and
  both extremes of each web in signed axial stress. This bound on
  elastic stress supplies no local stability or fatigue limit.

## Screen cheaply and recheck deliberately

The [design sweep](design-sweeps.md) shares a 96-element graded mesh,
processes 32 design and load pairs at once and samples four stations per
element, retaining both limits at joints. Rejecting a proof case avoids
a second solve. A skipped or unresolved check has a null verdict.
`proof.diagnostic` and `factored.diagnostic` report solver problems.
`factored.orders` records nonpositive orders at the external pressure.
Filter on the verdicts explicitly.

Of 2,000 combinations, 1,220 meet the shop rules. 694 pass the first
screen. 255 also pass the second. All requested solves completed in
this run. The first screen through both loads took 10.3 s on the Apple
M5 Pro test machine including compilation. This timing excludes path
searches and optimization. A fully solved path is more expensive.

Take the lightest survivor **at each stringer count** in mass order.
Double the mesh to 192 elements, sample ten stations per element, check
orders 0–160 and trace both load ranges with updated equilibrium. Stop
at the first of those leaders that resolves the retained **mode** scales,
clears the sampled stress screen and has a verified lower bracket above
1.10. The load factor below multiplies 42 kPa.

| ID | Stringers | Mass (kg) | Peak (MPa) | Vacuum factor | Pitches per hoop half wave |
|---:|---:|---:|---:|---:|---:|
| 262 | 84 | 439.11 | 103.36 | 1.14877 | 8.4 |
| 266 | 132 | 464.64 | 103.45 | 1.15629 | 13.2 |
| 270 | 168 | 483.79 | 103.50 | 1.16183 | 16.8 |
| 274 | 204 | 502.93 | 103.55 | 1.16727 | 20.4 |

All four have order five, 30 ring bays, 2 mm heads, 2 mm barrel skin
and 27 mm stock depth. The [spacing test](resolution.md) compares the
hoop pitch with \(\pi r/5\). The extra 63.83 kg between the first and
fourth rows buys a small increase in ideal buckling pressure. It also
changes how well smearing can describe that mode. This selection rule
compares four leaders. A detailed check could justify a lighter design.

**A strength warning remains.** At proof on drawing 274 the meridional
pitch is about 0.30 times the characteristic strain length. Investigate
the joint and nearby bays before using those stresses. The model cannot
exclude local pocket buckling, member crippling or imperfection sensitivity.

## How much does a continuous relaxation buy?

Hold the counts of 274 fixed. A SciPy SLSQP solve minimizes mass subject
to the drawing limits, proof stresses and a nonlinear vacuum bifurcation
factor of 1.10. Each evaluation locates the signed governing samples
again, differentiates the corresponding fixed probes and recomputes the
critical mode. The two head rows of the [response Jacobian](sensitivity.md)
contribute to a single gauge variable. The optimizer uses the gradient of
one isolated buckling branch. Its validity can end at a mode switch or
a tie between stresses. Recheck the independent vacuum stresses and the
entire proof path afterwards.

Seven evaluations give 2.000 mm heads, 1.97518 mm skin and 26.37186 mm
overall height, for 496.87 kg. A separate 288-element replay gives
104.99 MPa and a factor bracket of 1.099995–1.100006. The requested
factor lies inside that bracket. The lower bound does **not** establish
positive reserve. These dimensions also fall between the offered stock
sizes. The 6.07 kg difference indicates the scale of potential savings
near this discrete drawing. It does not establish a global optimum.
