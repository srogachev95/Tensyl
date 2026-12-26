# First Homogenized Cell

Add two perpendicular families of blade ribs to the skin from the previous page.
Each blade is 25 mm high and 2 mm thick. The repeat rectangle is 150 mm along
`e1` and 100 mm along `e2`: ribs running along `e1` are therefore **100 mm apart**.

[![Repeat dimensions and positive rib eccentricity](../assets/diagrams/repeat-offset.svg)](../assets/diagrams/repeat-offset.svg "Open full-size diagram")

The dashed repeat boundary is centered on a rib intersection and lies halfway
to the neighboring intersections. It encloses one complete rib length in each
direction and the surrounding skin.

The blade centroid is 13.5 mm above the skin midplane. The stock
height includes the 2 mm skin.

Continue the previous page's Python session:

```python
--8<-- "docs/examples/scripts/walkthrough.py:grid"
```

## What the Ribs Add

--8<-- "docs/includes/walkthrough-comparison.md"

The ribs increase bending stiffness substantially because their material sits
away from the reference surface. For the `e1` ribs, with section area $A_r$,
centroidal second moment $I_y$, spacing $s$, and offset $z$:

$$
\begin{aligned}
\Delta A_{11}&=\frac{EA_r}{s},\\
\Delta B_{11}&=\frac{EA_rz}{s},\\
\Delta D_{11}&=\frac{E(I_y+A_rz^2)}{s}.
\end{aligned}
$$

These are the aligned-member terms in the
[energy assembly](../theory/tangent-plane-homogenization.md). The positive `B11`
means extension and bending are coupled about the skin midplane. Panel mass
counts the metal at a crossing once. The grid contributes
$1.35+0.90-0.018=2.232$ kg/m², giving 7.632 kg/m² including the skin.

[Load the panel](use-the-result.md) to see how the coupling affects curvature.
