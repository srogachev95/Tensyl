"""Solve three pressure states on a thin aluminum tank. All inputs in SI."""

import numpy as np

import tensyl as ts

aluminum = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6)
skin = ts.prepare(ts.Skin(thickness=0.002, material=aluminum))
tank = ts.Assembly(
    {
        "aft": ts.Shell(
            surface=ts.EllipsoidalHead(radius=1.5, depth=0.75, end="start"),
            section=skin,
            elements=48,
        ),
        "barrel": ts.Shell(
            surface=ts.Cylinder(radius=1.5, length=4),
            section=skin,
            elements=80,
        ),
        "forward": ts.Shell(
            surface=ts.EllipsoidalHead(radius=1.5, depth=0.75, end="end"),
            section=skin,
            elements=48,
        ),
    }
)
model = tank.prepare()
cases = [
    ts.Case(name="fill", pressure=20_000),
    ts.Case(name="hold", pressure=40_000),
    ts.Case(name="proof", pressure=60_000),
]
solutions = model.solve_many(cases, warm_start=True)
state = solutions["hold"].at("barrel", u=np.linspace(0, 1, 101))
print("Hoop line force at center (N/m)", state.membrane_force[50, 1])
print("Hoop stress at center, outward face (Pa)", state.skin_stress(face="outward")[50, 1])
print("Radius change at each end (m)", state.radial[[0, -1]])
