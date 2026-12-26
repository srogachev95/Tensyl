"""SI orthogrid used throughout the getting-started walkthrough.

Run from the checkout with ``uv run python docs/examples/scripts/walkthrough.py``.
"""

# Keep imports with the tutorial step that introduces them.
# ruff: noqa: E402

# --8<-- [start:skin]
import tensyl as ts

aluminum = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700)
skin_thickness = 0.002
skin = ts.Wall(ts.Sheet(skin_thickness, aluminum))
# --8<-- [end:skin]

# --8<-- [start:grid]
result = ts.orthogrid(
    skin=skin_thickness,
    total_height=0.027,
    material=aluminum,
    side="outward",
    stringers=ts.Rib(width=0.002, pitch=0.10),
    rings=ts.Rib(width=0.002, pitch=0.15),
)
# --8<-- [end:grid]

# --8<-- [start:loads]
state = result.solve(membrane_force=[10_000, 0, 0], moment=[0, 0, 0])
rib_loads = state.rib_forces()
# --8<-- [end:loads]

# --8<-- [start:save]
from pathlib import Path

from tensyl.io import read_json, write_json


def save_result(path: Path):
    """Save the complete result and read it back for the next analysis step."""
    write_json(result, path, units={"length": "m", "force": "N", "mass": "kg"})
    return read_json(path)


# Call save_result(Path("panel.json")) to write into your working directory.
# --8<-- [end:save]

if __name__ == "__main__":
    print(result.abd)
    print(state.strain, state.curvature)
    print(rib_loads)
