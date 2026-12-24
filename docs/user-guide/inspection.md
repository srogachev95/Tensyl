# Inspect a solved shell

The barrel in the [joined tank](../getting-started/first-tank.md) carries
tensile hoop force under internal pressure. Near the head, bending can still
put the inner tip of a stringer into compression. Inspect that change beside
the displacement and buckling shape before using a midspan stress for sizing.

From the development checkout, run

```bash
uv run --extra solver tensyl example tank > tank.yaml
uv run --extra solver tensyl run tank.yaml --html tank.html --format text
```

Open `tank.html` in a browser. The file includes the drawing, sampled fields,
Fourier coefficients of the reported modes, design rows and calculation
record. It works offline. The download buttons give you the normalized input
and the [JSON record](studies.md) including all numerical diagnostics.

In an automatic study, open **Angular convergence** in the calculation
record. Check each value, its change and the reason for its quality.
**Sampled extremes** gives the corresponding assessment for each feature.
A fixed prestress result has its own table. A missing factor means
the calculation did not establish a usable multiplier.

## Check a feature

1. In `service` select the inward stringer axial stress. Gray parts have
   no corresponding member. Choose **Minimum**. In the example the
   nominal stress is −16.27 MPa at x = 1.55526 m, about 55 mm from the joint.
   **Maximum** gives +10.75 MPa. The two locations are sampled extremes.
   The solver can resolve a shorter variation than the drawing can justify
   smearing. Check the [pitch and response lengths](resolution.md) below
   the profile.
2. Drag to orbit. Pick a point on the shell or the meridional plot. The
   color shading interpolates between samples. The numeric reading always
   comes from a stored sample. A dashed marker lies on the far side.
   The arrow buttons step through both element limits, even where two
   consecutive readings share an axial coordinate. **Stations** shows
   meridional element boundaries. All fields use the smeared shell.
3. Select `vacuum`. The shape uses the actual Fourier coefficients of the
   trial direction with its largest sampled nodal displacement normalized
   to one. Use the azimuth slider to follow a lobe. The percentage controls
   how far to draw that shape relative to the largest sampled radius. Only
   equilibrium results use physical displacement units. A mode carries no
   prediction of postbuckling deformation.

The profile CSV follows the selected azimuth. It preserves part order,
zero-based element or node number within the part, local parameter, side,
reference x and radius, angle in radians, the stored value in model units
and the value in display units. For modes the two value columns both
carry relative motion. The display uses wall axes, positive outward offset,
engineering shear and engineering twist. Translation components are axial,
radial and positive azimuthal.

## Write a file from Python

```python
import tensyl as ts
from tensyl import study

analysis = study.run(study.parse(study.example("tank")))
analysis.write_html("tank.html")
ts.write_html(
    "fields.html",
    analysis.objects["service"],
    analysis.objects["vacuum"],
    title="Joined tank",
    units="SI",
    samples_per_element=6,
)
```

The second form works with solutions and searches directly. It saves
the fields and shapes without a study input or the full calculation
record. Refine samples and angular resolution separately from the mesh
and equilibrium orders. In a search with no upper witness the inspector
shows the last lower equilibrium. Read `search` before drawing a conclusion.
A study includes all requested rows even when the browser shows only the
first hundred. Filter a large population before exporting.

## Inspect the force jump at a weld land

Run `tensyl example lands | tensyl run --html lands.html --format text`.
The first view opens at the middle of the land and the middle of the
barrel. **Land edge** and **Bay edge** read the two physical sections
at the same angle. The field uses the signed `N11` at that point.
[Pickup](lands.md#how-much-force-does-the-land-pick-up) compares the
integrated means over all the lands and the remaining acreage at the
selected station. It can be unavailable under load reversal.

Select a **Family** to see its lowest tangent mode at the service load.
The governing family has the smallest work ratio. A positive ratio
indicates positive work in the tested space at this load. Keep the
separate warning about force balance in the next two orders in view.
The example intentionally stops early to show how a mode can settle
before the force jump at a land has converged.

The ring chart shows one complete equilibrium sector. Shading marks
each land, and each boundary has two samples. Gray areas, gaps in the
line and empty CSV cells mean the feature is unavailable. Toggle to
**Meridian** for the axial profile. On a taper that view takes the closest
sample in angle at each station. The CSV records the actual angle in
radians, the region and the meridional side of each sample. In the ring
plot the sector can wrap inside a bay. Plot against `profile_theta` to
keep both sides of the jump together. It differs from `theta` by a
whole sector where the plot wraps.

Use **End** to look along the axis, scroll to zoom about the cursor,
Shift-drag to pan and **Fit** to restore the original view. For a
`trace` job the inspector opens the equilibria at the turning points
or the final step if there are no turns. The first sampled loss gets
a separate mode view when available. Compare the two factors on the
[cap example](continuation.md). A frozen prestress prediction has
no load bracket. Its view identifies the method explicitly.
