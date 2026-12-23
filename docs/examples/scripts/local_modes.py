"""Check the skin and both ribs under combined compression and shear, in SI."""

import numpy as np

import tensyl as ts

wall = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    stringers=ts.Ribs(width=0.002, pitch=0.100),
    rings=ts.Ribs(width=0.002, pitch=0.150),
    material=ts.IsotropicMaterial(E=70e9, nu=0.33),
    side="inward",
)
section = ts.prepare(wall, model="periodic", spans=(10, 6, 3))
increment = section.solve(membrane_force=[-100_000, -5_000, 70_000], curvature=[0, 0, 0])
local = section.prepare_local(support="grid_lines", phases=ts.phase_grid(8))
result = local.solve(increment)

if result.mode is not None:
    print("Elastic multiplier", result.factor)
    print("Phase / pi", np.asarray(result.mode.phase) / np.pi)
    print("Elastic energy by plate", dict(result.mode.energy_fractions))
    a = np.linspace(0, wall.rings.pitch, 41)
    midline = result.mode.at("skin", a=a, b=wall.stringers.pitch / 2)
    print("Largest sampled outward component", midline[:, 2].max())
