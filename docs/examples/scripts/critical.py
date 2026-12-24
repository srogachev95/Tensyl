"""How pressure and gauge change the next axial compression multiplier. SI."""

import numpy as np

import tensyl as ts

material = ts.IsotropicMaterial(E=70e9, nu=0.0)
gauge = 0.003
tube = ts.Shell(
    surface=ts.Cylinder(0.5, 1.0),
    section=ts.prepare(ts.Skin(thickness=gauge, material=material)),
    elements=48,
)
model = ts.Assembly({"tube": tube}).prepare(
    start=ts.Edge(axial=True, radial=True, circumferential=True),
    end=ts.Edge(radial=True, circumferential=True),
)
pressure = ts.Case(name="fill", pressure=50000.0, caps=True)
# Hold this load scale fixed even when the drawing changes.
reference = 2 * np.pi * material.E * gauge**2 / np.sqrt(3.0)
compression = ts.Case(name="crush", axial_force=-1.11 * reference, caps=True)

if __name__ == "__main__":
    check = model.buckling(
        compression, preload=pressure, orders=range(35), intervals=4, rtol=1.0e-7
    )
    slopes = check.linearize(wrt=("tube.thickness", "preload.pressure", "increment.axial_force"))
    print(slopes.table())
    print(
        "Added compression magnitude per unit gauge",
        -compression.axial_force * slopes.gradient["tube.thickness"],
    )
