"""Nonlinear bending of a cantilevered aluminum shell. SI units."""

import numpy as np

import tensyl as ts

wall = ts.Wall(ts.Sheet(0.01, ts.IsotropicMaterial(E=70000000000.0, nu=0.33)))
shell = ts.Shell(surface=ts.Cylinder(2.0, 16.0), wall=wall, elements=40)
tube = ts.Assembly({"barrel": shell}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
model = tube.fourier(orders=range(5))
result = model.solve(ts.Case(name="cantilever"), loads=[ts.BendingMoment(moment=3e6)])
state = result.at(
    "barrel",
    u=np.linspace(0, 1, 41)[:, None],
    theta=np.deg2rad(np.arange(0, 360, 5)),
)
print("Midspan compression (N/m)", state.membrane_force[20, :, 0].min())
print("Tip ovalization amplitude (mm)", 1000 * abs(result.amplitude(2)[-1, 1]))
