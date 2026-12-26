"""Take one panel from a spacing trade through a solver handoff in SI."""

# ruff: noqa: E402
# --8<-- [start:setup]
import numpy as np

import tensyl as ts

metal = ts.IsotropicMaterial(70e9, 0.33, density=2700, alpha=23e-6)
stiffness = ts.orthogrid(
    skin=0.002,
    total_height=0.027,
    side="outward",
    material=metal,
    stringers=ts.Rib(0.002, 0.1),
    rings=ts.Rib(0.002, 0.15),
)
# --8<-- [end:setup]

# --8<-- [start:sweep]
spacing = np.array([0.06, 0.08, 0.10, 0.12, 0.15, 0.20])
panels = stiffness.resize(stringer_pitch=spacing)
rows = [
    dict(spacing=p, A11=a, D11=d, areal_mass=m)
    for p, a, d, m in zip(
        spacing, panels.A[:, 0, 0], panels.D[:, 0, 0], panels.areal_mass, strict=True
    )
]
# --8<-- [end:sweep]

# --8<-- [start:abaqus]
from tensyl.adapters import abaqus_shell_general_section

keywords = abaqus_shell_general_section(stiffness, elset="PANEL")
# --8<-- [end:abaqus]

# --8<-- [start:sp8007]
# Check aligned axes before reducing the bending terms.
A, B, D = stiffness.A, stiffness.B, stiffness.D
for block in (A, B, D):
    if np.max(abs(block[:2, 2])) > 1e-12 * np.max(abs(block)):
        raise ValueError("Keep the full matrix for off-axis coupling.")
Dbar_xy = 2 * D[0, 1] + 4 * D[2, 2]
# --8<-- [end:sp8007]

if __name__ == "__main__":
    print(rows)
    print(keywords)
