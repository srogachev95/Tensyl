"""Locate the governing nominal rib compression and replay the selected state in SI."""

import numpy as np
import polars as pl

import tensyl as ts

wall = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.027,
    side="inward",
    stringers=ts.Ribs(width=0.002, pitch=0.100),
    rings=ts.Ribs(width=0.002, pitch=0.150),
    material=ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700, alpha=23e-6),
)
section = ts.prepare(wall)
part = ts.Shell(surface=ts.Cylinder(2.0, 4.0), section=section, elements=64)
model = ts.Assembly({"barrel": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge())
lateral = model.fourier(orders=range(4))
pressure = model.solve(ts.Case(name="fill", pressure=40000, caps=True))
side = lateral.solve(
    ts.Case(name="side", pressure=15000, caps=True),
    loads=[ts.LateralForce(force=220000.0, angle=np.pi / 6)],
)
cases = {s.case.name: s for s in (pressure, side)}
extremes = ts.strength(cases, samples_per_element=5, angles=96)
critical = (
    extremes.filter((pl.col("quantity") == "axial_stress") & (pl.col("extreme") == "min"))
    .sort("value")
    .row(0, named=True)
)
print(critical)
state = cases[critical["case"]].at(
    critical["part"], u=critical["u"], theta=critical["theta"], side=critical["side"]
)
stress = state.recover().axial_stress(member=critical["index"], fiber=critical["fiber"])
np.testing.assert_allclose(stress, critical["value"], rtol=1e-10)
print("Skin loads", state.load_split().skin)
print("Resolution", side.resolution(samples_per_element=5, angles=96))
