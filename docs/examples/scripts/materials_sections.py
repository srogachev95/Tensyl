"""Membrane compliance for a laminated blade, in SI units."""

# --8<-- [start:laminate]
import numpy as np

import tensyl as ts

carbon = ts.OrthotropicPlyMaterial(
    E1=135e9,
    E2=10e9,
    G12=5e9,
    nu12=0.3,
    G13=5e9,
    G23=3.8e9,
    density=1600,
    alpha1=-0.2e-6,
    alpha2=30e-6,
)
symmetric = ts.Wall(*ts.layup(carbon, 0.000125, "[0/±45/90]s"))
unsymmetric = ts.Wall(*ts.layup(carbon, 0.0005, "[0/90]"))
# --8<-- [end:laminate]

# --8<-- [start:blade]
t = symmetric.height
effective_E = 1 / (t * np.linalg.inv(symmetric.A)[0, 0])
equivalent = ts.IsotropicMaterial(effective_E, 0.3, density=carbon.density)
blade = ts.Grid(0.025, equivalent, ts.Rib(t, 0.10, GJ=0.0))
panel = ts.Wall(*symmetric.layers, blade)
# --8<-- [end:blade]

# --8<-- [start:thermal]
aluminum = ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23e-6)
metal_skin = ts.Wall(ts.Sheet(0.002, aluminum))
free = metal_skin.solve(membrane_force=[0, 0, 0], moment=[0, 0, 0], delta_temperature=50.0)
free_strain = free.strain
# --8<-- [end:thermal]
