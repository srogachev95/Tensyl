"""Choose harmonics for one bending load. SI throughout."""

import tensyl as ts

sheet = ts.Skin(thickness=0.01, material=ts.IsotropicMaterial(E=70e9, nu=0.33))
wall = ts.Shell(surface=ts.Cylinder(2.0, 16.0), section=ts.prepare(sheet), elements=20)
beam = ts.Assembly({"wall": wall}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
initial = beam.fourier(orders=(0, 1)).solve(
    ts.Case(name="bend"), loads=[ts.BendingMoment(moment=3e6)]
)
targets = {
    "radial": ts.Probe("wall", "radial", u=1.0, theta=0.2),
    "compression": ts.Peak("wall", "sigma11", criterion="min", angles=160),
}
check = initial.enrich(through=12, probes=targets)
print(check.status)
print(check.history.select("added", "wider_residual", "settled"))
print(check.responses.filter(name="compression"))
