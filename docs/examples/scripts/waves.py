"""Compare two ideal buckling modes on a single integral wall in SI."""

import tensyl as ts

wall = ts.orthogrid(
    skin=0.002,
    total_height=0.027,
    side="inward",
    stringers=ts.Rib(width=0.002, pitch=0.1),
    rings=ts.Rib(width=0.002, pitch=0.15),
    material=ts.IsotropicMaterial(E=70000000000.0, nu=0.33, density=2700, alpha=2.3e-05),
)
shell = ts.Shell(surface=ts.Cylinder(2.0, 4.0), wall=wall, elements=96)
model = ts.Assembly({"tank": shell}).prepare(
    start=ts.Edge(axial=True, radial=True, circumferential=True),
    end=ts.Edge(radial=True, circumferential=True),
)
for case in (
    ts.Case(name="vacuum", caps=True, pressure=-200_000),
    ts.Case(name="compression", caps=True, axial_force=-32_000_000),
):
    result = model.buckling(case, orders=range(101), intervals=5)
    print(case.name, result.status, result.lower, result.upper)
    for mode in result.modes:
        for check in mode.resolution():
            print(check.part, mode.order, check.half_wave, check.p_over_response, check.findings)
