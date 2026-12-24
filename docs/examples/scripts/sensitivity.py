"""Movement of a rib tip competes with redistribution of the shell loads. SI units."""

import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.33, alpha=23e-6, density=2700)
wall = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    side="inward",
    material=metal,
    stringers=ts.Ribs(width=0.002, pitch=0.100),
    rings=ts.Ribs(width=0.002, pitch=0.150),
)
base = ts.Skin(material=metal, thickness=0.003)
model = ts.Assembly(
    {
        "base": ts.Shell(surface=ts.Cylinder(1.5, 1.0), section=ts.prepare(base), elements=12),
        "tube": ts.Shell(surface=ts.Cylinder(1.5, 2.0), section=ts.prepare(wall), elements=20),
    }
).prepare(start=ts.Edge.clamped(), end=ts.Edge())
case = ts.Case(
    name="combined", pressure=80000.0, caps=True, axial_force=-1.0e5, delta_temperature=-20.0
)
targets = {
    "tip": ts.Probe("tube", "axial_stress", u=0.0, member="stringer", fiber="inward"),
    "skin": ts.Probe("tube", "von_mises", u=0.18, fiber="inward"),
}
variables = (*model.dimensions, "pressure", "delta_temperature", "axial_force")

if __name__ == "__main__":
    state = model.solve(case)
    result = state.linearize(targets, wrt=variables)
    print(result.table())
    print(result.gradient("tip"))
