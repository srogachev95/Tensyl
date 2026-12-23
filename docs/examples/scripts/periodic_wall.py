"""Use one periodic orthogrid cell to recover stresses and member loads. SI."""

import tensyl as ts

wall = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    stringers=ts.Ribs(width=0.002, pitch=0.100),
    rings=ts.Ribs(width=0.002, pitch=0.150),
    material=ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6),
    side="inward",
)
section = ts.prepare(wall, model="periodic", spans=(10, 6, 3))
held = section.solve(membrane_force=[-100_000, 0, 0], curvature=[0, 0, 0])
web = held.plate_stress("stringer")
print("Stringer axial force (N)", held.recover().axial_force[0])
print("Mean axial stress (MPa)", web.weights @ web.stress[:, 0] / web.weights.sum() / 1e6)
print("Relative free force residual", section.cell_residual)
