# Apply Loads and Save the Result

Apply a membrane force of 10,000 N/m in the `e1` direction. Set all other
membrane forces and all applied moments to zero. Use the wall from
the [previous page](first-homogenized-cell.md).

```python
--8<-- "docs/examples/scripts/walkthrough.py:loads"
```

`state.strain` and `state.curvature` use the order 11, 22, 12.
The first has dimensionless entries and the second uses inverse metres.

--8<-- "docs/includes/walkthrough-response.md"

Although the applied moment is zero, the panel curves. Its ribs are above the
reference surface, so axial load carried by those ribs produces a moment about
that surface. The negative curvature balances that moment. This is why solving
with the complete `A`, `B`, and `D` blocks matters for an eccentric panel.

The recovered axial force is for **one physical rib**. See
[member loads](../user-guide/homogenization.md#strains-and-member-loads)
for the bending moment and torque.

## Inspect and Save

```python
--8<-- "docs/examples/scripts/walkthrough.py:save"
```

`save_result` preserves the drawing. Save the load case in a
[study](../user-guide/studies.md) to repeat the shell analysis.
