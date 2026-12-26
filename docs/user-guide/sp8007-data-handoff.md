# SP-8007 Data Handoff

Extract the barred stiffness coefficients used by an orthotropic-cylinder
calculation while keeping the full ABD stiffness alongside them. For a cylinder,
local `e1` is axial and `e2` is circumferential.

## Coefficient Extraction

For the built-in `Cylinder`, Tensyl's local `e1` direction is axial and local
`e2` is circumferential. Under the SP-8007 Section 4.1.2 orthotropic-cylinder
assumption that the orthotropy axes coincide with those directions, the barred
coefficients used in Eqs. 54-59 and 71-81 map to Tensyl's local ABD stiffness as:

| SP-8007 coefficient | Tensyl source |
| --- | --- |
| `Ebar_x` | `A[0, 0]` |
| `Ebar_y` | `A[1, 1]` |
| `Ebar_xy` | `A[0, 1]` |
| `Gbar_xy` | `A[2, 2]` |
| `Dbar_x` | `D[0, 0]` |
| `Dbar_y` | `D[1, 1]` |
| `Dbar_xy` | `2*D[0, 1] + 4*D[2, 2]` |
| `Cbar_x` | `B[0, 0]` |
| `Cbar_y` | `B[1, 1]` |
| `Cbar_xy` | `B[0, 1]` |
| `Kbar_xy` | `B[2, 2]` |

`Dbar_xy` combines bending and twisting as `2*D12 + 4*D66`, following the
engineering twist convention. It has the same force–length units as `D`.

## Orthogrid Handoff

Extract the constants directly from the three blocks. The mapping
above follows [SP-8007, section 4.1.2](../validation/sp8007-reconciliation.md).
The script checks the omitted 16 and 26 terms before using the reduction.

```python
--8<-- "docs/examples/scripts/panel_workflows.py:setup"
--8<-- "docs/examples/scripts/panel_workflows.py:sp8007"
```

Keep the datum, radius and length with the matrix. The constants have
units N/m for extension, N for coupling and N m for bending in SI.

## Isogrid Variant

Use `ts.isogrid` and the same mapping. Include eccentricity when
checking the [parallel-axis correction](../validation/sp8007-reconciliation.md#correcting-the-isogrid-typo).

## Symmetric Laminate Variant

A symmetric layup can retain bending and twisting coupling through
$D_{16}$ and $D_{26}$. Check these entries before using an aligned
orthotropic formula. Keep the full ABD matrix if the reduction loses
terms that matter to the mode under study.
