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
Compare `candidate-290.html`, including its **Competing** mode.
Each file has matching YAML input and a JSON record. Reproduce
either independently with `tensyl run stock.yaml --format text` or
`tensyl run candidate-290.yaml --format text`. The two files capture
the selected drawings and load checks. The Python script owns the
stock list, screening rules and optimization.
`stock.parquet` holds the entire population, including excluded rows.
`rechecks.csv` gives the refined factors, spacing and strain warnings
for each candidate examined in mass order. `iterations.csv` holds the continuous design evaluations. In the latter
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
this run. With the compiled cache available, the two screens took
1.626 s on an Apple M5 Pro with ten Numba threads. Rechecking
the first 43 survivors took another 21.171 s. See the
[sweep measurements](design-sweeps.md) for software versions.

Recheck the survivors **in mass order**, keeping their original IDs.
Double the mesh to 192 elements, sample ten stations per element, test
orders 0–160 and trace both load ranges with updated equilibrium. Require
the sampled stress bound, a verified lower vacuum factor of at least
1.10 and no spacing warnings on the governing mode. The vacuum factor
multiplies 42 kPa. On drawings that meet those conditions, check
[competing orders](stability.md#check-for-a-change-of-governing-order)
within another **5%** of the first upper factor. Apply the same modal
spacing checks to these as well. Five percent is an illustrative
sensitivity study. It has no calibration as an allowable or a knockdown.

| ID | Stringers | Depth (mm) | Mass (kg) | Peak (MPa) | Vacuum factor | Order | Pitches per hoop half wave |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 262 | 84 | 27 | 439.11 | 103.36 | 1.14877 | 5 | 8.4 |
| 266 | 132 | 27 | 464.64 | 103.45 | 1.15629 | 5 | 13.2 |
| 270 | 168 | 27 | 483.79 | 103.50 | 1.16183 | 5 | 16.8 |
| 290 | 168 | 30 | 499.09 | 102.04 | 1.48636 | 4 | 21.0 |
| 274 | 204 | 27 | 502.93 | 103.55 | 1.16727 | 5 | 20.4 |

These five drawings have 30 ring bays and 2 mm head and skin gauges.
The [spacing test](resolution.md) compares hoop pitch with \(\pi r/n\).
The 38th drawing examined, 290, is the first to meet the conditions
on the **first** mode. Taking only the lightest design at each
stringer count would have missed it. The difference from drawing 270
is a 3 mm increase in stock depth. The controlling order changes.

The order-four bracket on drawing 290 stays within 1.48635–1.48637
at 96, 192, 288 and 384 elements. Solving order five separately gives
1.51402–1.51404 at 192 and 384 elements, only 1.86% higher. It has
16.8 pitches per hoop half wave and triggers a spacing check. If that
shape matters, resolve it in a detailed analysis.

Drawing 274 is the 43rd candidate examined. It has no additional sampled
crossing in the 5% window. The script carries it forward under the
illustrative screening rule. It weighs 3.85 kg more than drawing 290 and
has a lower predicted instability load, so both merit a closer look. A model
resolution warning alone cannot tell us which structure is stronger.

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
