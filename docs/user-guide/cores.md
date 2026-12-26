# Choose a core

The distance between the faces sets much of a sandwich's bending
stiffness. The core shear modulus sets how well those faces work
together at a particular wavelength. Ask for both shear directions
and the density at the service condition.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(70e9, 0.33, density=2700)
face = ts.Sheet(0.00075, metal)
core = ts.Core(0.025, G13=310e6, G23=150e6, density=50)
panel = ts.sandwich(face, core, face)
print(panel.faces, panel.wave_bending, panel.shear)
```

These are illustrative SI inputs. The sandwich datum lies halfway
between the outside surfaces. A core carries transverse shear and
adds mass. Its in-plane stress is zero in this approximation.
Use a grid between faces for continuous webs that carry axial load.

## Estimate regular expanded honeycomb

```python
estimate = ts.Core.honeycomb(0.025, metal, foil=0.00005, cell=0.0032, ribbon=1)
trial = ts.sandwich(face, estimate, face)
```

Measure cell size across flats. Set `ribbon=2` if the double walls
follow the circumferential axis. The [estimate and supplier comparison](../theory/wall.md#estimating-honeycomb-properties)
show the size of the discrepancy to expect for one aluminum product.

## Check the buckle

The shell solution omits transverse shear deformation. Its sandwich
buckling load can be high. Review [resolution](resolution.md) for
`transverse_shear` and verify a flagged design with a shear-flexible
model. Check face wrinkling, core crushing and adhesive strength separately.
