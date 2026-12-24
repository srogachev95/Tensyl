"""Axisymmetric limit pressures and an earlier symmetry-breaking mode."""

import tensyl as ts

material = ts.IsotropicMaterial(70e9, 0.3)
cap = ts.Shell(
    surface=ts.SphericalCap(1.0, half_angle_rad=0.16),
    section=ts.prepare(ts.Skin(thickness=0.002, material=material)),
    elements=32,
)
model = ts.Assembly({"cap": cap}).prepare(end=ts.Edge.clamped())
load = ts.Case(name="outside", pressure=-336000, caps=True)
path = model.trace(load, steps=100, step=0.06, displacement_scale=0.001, stop_after_turns=2)
table = path.table({"pole": ts.Probe("cap", "axial", u=0.0)})
for turn in path.turns:
    state = turn.solution()
    print("Turning point", -state.case.pressure, state.at("cap", u=0.0).axial)
check = model.buckling(
    load, orders=range(31), max_factor=0.94, intervals=8, rtol=1e-5, tolerance=1e-8
)
print("Earlier loss", check.order, check.lower, check.upper)
