# Where does the stringer carry the load?

The [analytical wall](prepared-wall.md) gives the force in a rib. You can
also ask how that force spreads from the root to the tip, and what the web
crossing does to the skin. Use the same drawing with `model="periodic"`.
Tensyl solves a repeating bay and saves the displacement fields of six
independent tests. Changing the force, curvature or temperature then costs
a matrix product.

Run `uv run --extra solver python docs/examples/scripts/periodic_wall.py`.
The drawing and units match the analytical example.

```python
--8<-- "docs/examples/scripts/periodic_wall.py"
```

Holding this wall flat takes about 1,983 N of compression per stringer,
or 39.66 MPa averaged over the 2 by 25 mm web. Removing the reaction
moment brings the force down to 537 N. Pass the same section to
[an assembled shell](assembly.md) and call `plate_stress("stringer")` on
the result of `solution.at(...)` to use the strains that actually develop.

## Read the field

Each point has two physical coordinates `a` and `b`. Integrate with
`weights`, the area represented by each point. The final two axes of
`stress` are point and \((\sigma_{aa},\sigma_{bb},\tau_{ab})\). Leading
axes are the section states you asked for.

| Plate | Along a | Along b | Positive through-thickness `offset` |
|---|---|---|---|
| `"skin"` | axis 1 | axis 2 | outward |
| `"stringer"` | axis 1 | depth into the web | axis 2 |
| `"ring"` | axis 2 | depth into the web | axis 1 |

Depth starts at the skin midplane. The default offset is zero at each
plate midsurface. Use half its thickness to reach a face. The section's
`skin_stress(face=...)` gives the area mean. For the ribs, `recover()`
integrates web axial stress and web shear, averages along the rib and
gives the bending moment about its centroid. Beam torque, beam in-plane
shear force and section transverse shear stiffness are unavailable.

## What the cell solves

A flat skin and two perpendicular webs share the same isotropic material.
Each midsurface carries the plane-stress membrane and bending energy of
a Kirchhoff–Love plate. In local coordinates let \(u,v,w\) be tangential
and transverse displacements. The strains and changes in curvature are

\[
 e=(u_{,a},v_{,b},u_{,b}+v_{,a}),\qquad
 k=-(w_{,aa},w_{,bb},2w_{,ab}).
\]

Integrate \(t\,e^T Qe+t^3 k^T Qk/12\) over each plate for twice the
elastic energy. Here \(Q\) is the plane-stress stiffness and \(t\) the
individual plate thickness. Tensyl uses open cubic B-splines with five
Gauss points per span in each direction. The three span counts run
along 1, 2 and web depth. For background see
[Kiendl and colleagues, 2009](https://doi.org/10.1016/j.cma.2009.08.013)
on continuous shell displacements and
[periodic plate cell problems](https://www.sciencedirect.com/science/article/pii/002076839190116W).

The junction and condensation below are specific to Tensyl. Rigid offsets
carry skin displacement and rotation to the web root. The tangential
derivative in the offset is matched at Greville points. A rigid crossing
ties displacement and rotation between webs. `crossing="released"` relaxes
the rotation tie only. The two plate energies add through the crossing.
The integral drawing still counts that volume once for mass.

Each imposed unit strain or curvature prescribes displacement and slope
jumps across the cell. The remaining fluctuations are periodic. Eliminate
dependent junction and boundary variables, fix the rigid translation at
one corner and minimize energy in the free variables. With \(L\) the
six columns of these minimizing displacements in physical units, \(K\)
the assembled plate stiffness and \(S\) the plan area,

\[
 C=\frac{L^T K L}{S},\qquad
 q=L\bigl(\epsilon_{11}-\alpha\Delta T,\epsilon_{22}-\alpha\Delta T,
          \gamma_{12},\kappa_{11},\kappa_{22},\kappa_{12}\bigr)^T .
\]

`cell_residual` measures the norm of the unbalanced free forces relative
to the full forces, in the scaled cell coordinates before converting the
curvature columns to physical units. The tests integrate both cut forces
and moments and recover all six work terms from the sampled stresses.

## Check the quantity you intend to use

For the flat example, refine all three directions together.

| Spans | \(A_{66}\) (MN/m) | \(D_{66}\) (N m) | Stringer force (N) | Most compressive axial sample in the web midplane (MPa) |
|---|---:|---:|---:|---:|
| 10, 6, 3 | 52.808 | 27.371 | −1,982.80 | −47.22 |
| 20, 12, 6 | 52.688 | 27.326 | −1,981.66 | −52.68 |
| 40, 24, 12 | 52.660 | 27.317 | −1,981.36 | −59.81 |

The mean force settles while the most compressive sample continues to
move. Keep the cut forces for sizing. A stress at the ideal sharp junction
needs a separate model of the actual detail. Use a representative flat
repeat away from changes in layout and check the pitch against curvature
and load variation. These six unit tests omit local normal pressure,
plasticity, damage, fillets and imperfections.

## How much does pressure bend the bay?

The global shell applies pressure through the change in enclosed volume.
You can add a local calculation when you can estimate how the ribs pick
up that pressure. Set the fraction carried by the stringers explicitly.
The remainder goes to the rings. Omit `stringer_pressure_share` to leave
this effect out. Treat the fraction as a modeling assumption and vary it
if the load transfer is uncertain.

```python
section = ts.prepare(wall, model="periodic", stringer_pressure_share=0.5)
held = section.evaluate(strain=[0, 0, 0], curvature=[0, 0, 0], bay_pressure=100_000)
print(held.bay_deflection)  # about 0.000138 m
print(held.plate_stress("skin", offset=0.001).stress[:, 1].min())
```

Positive pressure acts outward. The assembled solver uses the case pressure
automatically where this option is active. The cell treats it as a dead
load on the flat skin at small local deflection. `bay_deflection` is the
area mean relative to the weighted grid lines after removing the smooth
shell displacement. A center deflection will generally differ.

For unit pressure let \(f\) integrate outward skin displacement less the
weighted line means times the bay area. Split each family's reaction equally
between its two edges so the load has zero net force and first moment.
If \(T\eta\) is the imposed smooth polynomial and \(Z\) spans the free
periodic fluctuations, the additional work is \(p f^T (q-T\eta)\).
The same elastic factorization gives a seventh field

\[
 P=Z(Z^T K Z)^{-1}Z^T f,\qquad
 q=L\eta+Pp,\qquad h=(L-T)^T f/S .
\]

The work-conjugate section loads become \(C\eta-hp\) for mechanical
strain \(\eta\). The small extra displacement is
\(h^T\eta+p f^T P/S\). Tensyl includes this load in the equilibrium
and stability calculations. The tests check reciprocity, physical
force and moment cuts, and the single thrust on closed cylinder ends.

A useful limiting case directs all the pressure to the stringers while
the ring width approaches zero. Symmetry gives zero slope at each
stringer. Integrating \(D w''''=p\) for a strip of span \(b\) with zero
end displacement and slope gives \(w=p y^2(b-y)^2/(24D)\). Its mean
\(pb^4/(720D)\) is 0.26521 mm for the example skin and 100 kPa. A
16-span calculation across the strip at a ring width of 0.2 μm gives
0.26454 mm. This artificial thin-ring limit checks the pressure work.
Use a resolved panel if the load path, curvature or large local
deflection matters to the decision.
