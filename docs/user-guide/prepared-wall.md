# How much load does each rib carry?

A line load of 100 kN/m acts at the skin midplane of an aluminum
orthogrid. The ribs sit on the inward face. If a fixture holds the wall
flat, each stringer carries about 1,975 N in compression. If the same
wall can bend freely, the stringer carries only 534 N. The applied
force, drawing and material are identical.

Run [the complete example](../examples/scripts/prepared_wall.py) from the
repository with `uv run python docs/examples/scripts/prepared_wall.py`.

```python
--8<-- "docs/examples/scripts/prepared_wall.py"
```

The example uses m, N, Pa and kg. The 27 mm overall height includes the
2 mm skin. A stringer runs along axis 1, with 100 mm between stringers
along axis 2. Rings repeat every 150 mm along axis 1. Each web projects
25 mm from the inward skin face. Its centroid lies at −13.5 mm from
the skin midplane. See [axes and signs](../theory/conventions.md).

## Stop at the stiffness if that is all you need

`ts.prepare(wall)` returns the section used in both calculations. Inspect
`section.A`, `section.B`, `section.D`, `section.abd` and `section.As` for
the individual blocks, the assembled six by six tangent and the transverse
shear block. `section.areal_mass` is 7.632 kg/m². To check it, subtract the
volume milled from each opening from the original 27 mm plate. Subtracting
one rectangle leaves the common rib volume only once.

The default [analytical model](../theory/tangent-plane-homogenization.md)
sums the strain energies of the skin and two continuous blades. Each
member passes through the crossing. Blade torsion uses the open-strip
approximation and the blade shear corrections are omitted. The skin
supplies the transverse shear block. For a general beam cell the mass
also follows its additive member definition. `EnergyHomogenizer.compute`
records that mass assumption with the result. For the same drawing the two
complete blades give 7.650 kg/m² before subtracting their common volume. Use the physical orthogrid
drawing for the mass of an integral crossing. Unknown density gives `None`.

You can also prepare a `Skin`, any [cell pattern](rib-patterns.md), or an
`ABDStiffness` in the engineering shear convention. Use `section.capabilities`
to see which responses the supplied information supports. The drawing or
cell remains available, even when two different patterns give the same
matrix. Use `context=ts.ValidityContext(...)` to supply curvature and
response length scales. Review `section.validity.warnings` and
`section.assumptions` before choosing a model.

## Draw a laminated skin

Pass the plies from the inward face to the outward face. Their thicknesses
set the gauge. A positive offset moves the stack outward from the shell datum.
Here the outer face stays on the datum.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6)
plies = [ts.Ply(metal, 0.001), ts.Ply(metal, 0.002)]
section = ts.prepare(ts.Skin.laminate(plies, offset=-0.0015))
```

The [laminate calculation](materials-and-laminates.md) retains every ply
for stress recovery. Compare different stacks with `SectionSweep`. The
continuous sheet thickness derivative assumes a single isotropic material.

## Specify what restrains the panel

Let each triple be ordered 11, 22, 12, with engineering shear strain and
twist. Compression is negative. At fixed curvature solve
`A ε = N + N_T ΔT − B κ` and calculate the required moment. For an
applied moment solve the complete coupled system with both thermal
resultants added to the mechanical loads. For the flat panel above the
required moment about the reference has first component +266.63 N·m/m.
The freely bending panel takes a curvature of −0.03858 per meter in
direction 1. Use `section.evaluate(strain=..., curvature=...)` when both
kinematic quantities are already known.

A uniform temperature increment uses the expansion of each layer and
member. Given an imported matrix, supply `thermal` resultants for the
entire section per unit change about the same datum. To recover thermal
stress every layer and member also needs its own expansion. Set a known
zero explicitly.

## Evaluate multiple cases together

```python
loads = [[-100_000, 0, 0], [-80_000, 10_000, 5_000]]
states = section.solve(membrane_force=loads, moment=[0, 0, 0])
members = states.recover()
print(members.labels)
print(members.axial_force[:, 0])  # stringer in both cases
```

Leading axes broadcast across force, moment or curvature and temperature.
All states share the same matrix solve. Member forces and centroid moments
are per physical member in original cell order. The analytical model uses
the affine strain, with zero transverse shear strain. A recovered skin
stress is the in-plane plane-stress response at the indicated face.
Pressure bending within a bay, joint stresses and local instability
require additional analysis.

## Follow the load from the shell into each rib

Use the original drawing from the example above. Both the isolated
section and `solution.at(...)` from a [Fourier shell](coupled.md) expose
the same recovery.

```python
members = free.recover()
print(members.labels)
print(members.axial_stress(member="stringer", fiber="outward"))  # root
print(members.axial_stress(member="stringer", fiber="inward"))   # tip
print(members.axial_stress())  # centroid stress in every member
split = free.load_split()
print(split.skin, split.members, split.total)
```

The fibers are ordered along the wall normal, so the inward fiber is
the tip on this inward grid. On an outward grid the tip is the outward
fiber. With no `member` selection the final axis is the original
member index. An integer index works even when labels are repeated.

For a member with angle \(\theta\), project the wall strain along
\((c,s)=(\cos\theta,\sin\theta)\). The axial strain at any occupied
height is \(c^2\epsilon_{11}(z)+s^2\epsilon_{22}(z)+cs\gamma_{12}(z)\).
The factor on engineering shear is \(cs\). Subtract the member's free
thermal strain. For a homogeneous member this gives the same axial stress
as the centroidal force and moment formula

\[
 \sigma_x(z)= F/A + M_y(z-z_c)/I_y.
\]

The [affine member law](../theory/tangent-plane-homogenization.md)
sets in-plane bending curvature to zero. The reported axial stress
excludes any contribution from local distortion, torsional warping,
rib intersections or fillets. Check torque separately. A physical
`BeamProfile` holds area, centroidal inertia and both signed extents
from the centroid. All isotropic thin-wall builders preserve those
data, including the actual outer edges of flanges. Orient the section
drawing's positive z along the wall normal when using an asymmetric
profile. A change in centroid offset alone translates a profile.

`load_split()` transforms each rib's five work-conjugate actions back
to the six shell resultants, multiplying by its total represented length
per cell area. This includes the eccentric axial moment, member torsion
and both shear and orientation transformations. The remaining load belongs
to the baseline plate, which may itself be a sandwich. Each row ends in
\(N_{11},N_{22},N_{12},M_{11},M_{22},M_{12}\) per unit width. The tests
check that remainder against a direct calculation on the unstiffened
plate for every named pattern.

A raw `BeamSection` supplies actions. To obtain axial stress too, retain
the geometry or attach a compatible homogeneous `BeamProfile`. The
coefficient-only interchange format carries no physical profiles. Keep
the drawing for strength recovery.

## What happens at a ply interface?

The two plies have the same total strain at the interface. They can have
different stresses there. Inspect both limits before choosing a governing
face. The same call works for a state returned by `solution.at(...)`.

```python
stress = states.ply_stress(axes="material")
for i, layer in enumerate(section.layers):
    print(layer.ply.label, layer.inward, layer.outward)
    print(stress[..., i, 0, :])  # inward limit of this layer
    print(stress[..., i, 1, :])  # outward limit of this layer
outer = states.skin_stress(face="outward")
print(ts.principal_stresses(outer))
print(ts.von_mises(outer))
```

The final three axes of `ply_stress()` are layer, face and component.
Layers run from inward to outward, including separated sandwich skins.
The components are \((\sigma_{11},\sigma_{22},\tau_{12})\) in the wall
frame by default. Use `axes="material"` for the fiber and transverse
directions in each ply. For a sandwich, `skin_stress` picks the exposed
face of the innermost or outermost sheet.

Classical laminate theory gives the stress in the wall axes as
\(\bar Q(\epsilon+z\kappa-\bar\alpha\Delta T)\). See
[NASA RP-1351](../references.md#plates-shells-and-laminates).
The plate builders keep the signed position and orientation of each
ply through changes of frame and datum. A stack can contain gaps.
A bare matrix, including a coefficient-only interchange record, cannot
identify physical faces. Superposing overlapping sheets also discards
their through-thickness interpretation. Preparation checks that the
retained stack integrates to the supplied plate stiffness.

`principal_stresses` returns the two in-plane eigenvalues in descending
order. The through-thickness principal stress is zero in plane stress.
For ductile isotropic stock `von_mises` gives
\(\sqrt{\sigma_{11}^2-\sigma_{11}\sigma_{22}+\sigma_{22}^2+3\tau_{12}^2}\).
Choose material-specific criteria for a composite. Interface peel, local
pocket bending and rib junction concentrations require additional analysis.

## Keep a plate face flush at a thickness step

Let the reference coincide with the midplane of a 2 mm acreage skin.
If a 4 mm land shares the **outward** face, its midplane is 1 mm inward
of the reference. Give the land this signed displacement directly.

```python
import tensyl as ts

alloy = ts.IsotropicMaterial(E=70e9, nu=0.33, alpha=23e-6)
land = ts.prepare(ts.Skin(material=alloy, thickness=0.004, offset=-0.001))
print(land.layers[0].inward, land.layers[0].outward)
```

The two faces now lie at −3 and +1 mm. For midplane offset \(e\),
integrating the linear strain through a homogeneous sheet gives
\(B=eA\), \(D=(t^2/12+e^2)A\) and \(M_T=eN_T\).
See [the reference transformation](../theory/conventions.md).
The optional `offset` in a study uses this same sign. Thickness and offset
are independent dimensions. [Vary both](sensitivity.md) to keep a face
flush as the gauge changes, in a sweep or in a local derivative.
Pressure work and the surface area for mass remain on the specified shell
reference. Local eccentricity enters through section energy and recovery.
