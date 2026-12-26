"""Check the same orthogrid with and without a reaction moment. All inputs in SI."""

import tensyl as ts

aluminum = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6)
wall = ts.orthogrid(
    skin=0.002,
    total_height=0.027,
    stringers=ts.Rib(width=0.002, pitch=0.1),
    rings=ts.Rib(width=0.002, pitch=0.15),
    material=aluminum,
    side="inward",
)
section = wall
force = [-100_000, 0, 0]
held = section.solve(membrane_force=force, curvature=[0, 0, 0])
free = section.solve(membrane_force=force, moment=[0, 0, 0])

if __name__ == "__main__":
    print(section)
    print("Flat panel, force per stringer (N)", held.rib_forces().axial[0])
    print("Free panel, force per stringer (N)", free.rib_forces().axial[0])
    print("Flat panel, inward skin stresses (Pa)", held.sheet_stress()[..., 0, 0, :])
