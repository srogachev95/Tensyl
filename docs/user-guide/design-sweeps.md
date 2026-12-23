# Search an orthogrid design space

Start with the [prepared wall example](prepared-wall.md). Suppose the shop
offers 81 skin gauges and 101 milling depths. To compare all 8,181 designs,
give each dimension its own axis. In this example the second dimension is
the total stock height, including the skin.

```python
import numpy as np

study = ts.OrthogridSweep(
    wall,
    skin_thickness=np.linspace(0.0015, 0.003, 81)[:, None],
    total_height=np.linspace(0.018, 0.035, 101)[None, :],
)
data = study.columns("D11", "areal_mass")
use = data["valid"] & (data["D11"] >= 3500)
if use.any():
    mass = np.where(use, data["areal_mass"], np.inf)
    best = study.design(int(mass.argmin()))
    check = ts.prepare(best)
    print(best, check.D[0, 0], check.validity.warnings)
```

The threshold of 3,500 N·m is an illustrative stiffness target.
It constrains the bending block at fixed midplane strain. Free in-plane
motion gives a different bending stiffness when the coupling block is
nonzero. Check actual restraints before using either value.

## Paired designs and large grids

An optimizer often supplies matching one-dimensional arrays. Two arrays
of length 100 define 100 paired candidates. The same arrays with shapes
(100, 1) and (1, 100) define 10,000. Unspecified dimensions, material and
rib side come from the baseline. The study owns a copy of each input axis.

`columns()` returns flat NumPy columns in C order. The last axis changes
fastest. Make a table directly with `pl.DataFrame(data)` if the client uses
Polars. Use `study.chunks("A11", "D11", size=8192)` to avoid collecting a
large product. Each chunk carries the global `candidate` index, the six
drawing dimensions, a boolean `valid` and the first error in `diagnostic`.
Invalid geometry keeps its row and receives NaN for the calculated values.
Missing density gives NaN for mass even with valid dimensions. The geometry
flag does not assess scale separation or strength.

The default output includes A11, A12, A22, A66, B11, B22, D11, D12, D22,
D66, As11, As22 and areal_mass. Symmetry and the orthogonal arrangement
fix the other entries. Use `ts.sweep` for a general cell builder and its
full validity report.

## Run a shared load envelope

```python
response = study.solve(
    membrane_force=[[-100_000, 0, 0], [-50_000, 25_000, 12_000]],
    moment=[0, 0, 0],
)
print(response.axial_force.shape)  # (81, 101, 2, 2)
```

The last two axes are load case and rib family (stringer then ring).
Each design uses one factorization across its cases. Supply `curvature`
instead of `moment` for prescribed bending. Forces act at the skin
midplane. The result contains all responses, so storage grows with the
product of designs and cases. Temperature stays fixed.

## Why the screening path is fast

For the two orthogonal blades, the [member energy](../theory/tangent-plane-homogenization.md)
reduces to scalar contributions. A rib of pitch p, centroid z and
centroidal bending stiffness EI adds EA/p, z EA/p and (EI + z² EA)/p
to the axial, coupling and bending entries in its direction. Its twist
is half the engineering twist in magnitude, so it adds GJ/(4p) to D66.
Apply these expressions to whole arrays. This avoids building beam
objects and multiplying rotation matrices for every design.

Run `uv run python benchmarks/designs.py` in a checkout to time preparation,
screening and a two-load envelope separately. The benchmark checks the
first thousand designs against individually prepared sections. These times
measure analytical sections. A nonlinear shell or cell stability analysis
has a separate cost.

## Reuse an assembly at fixed geometry

On a [prepared assembly](equilibrium.md), use `with_sections` for a
single redesign. Keep the same physical reference radius, support
conditions and station coordinates. Supply only the sections that change.

```python
alternative = model.with_sections({"barrel": ts.prepare(study.design(47))})
result = alternative.solve(ts.Case(name="proof", pressure=40_000))
print(alternative.assembly.mass, result.at("barrel", u=0.5).radial)
```

The models share interpolation, integration points and assembly indices.
Each owns its stiffness, thermal data and linearization. Earlier solutions
remain attached to their original drawing. A change that also moves the
physical reference surface requires a new meridian.
