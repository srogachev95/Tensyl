"""Fixed initial volume, fixed stringer and ring counts. Dimensions in SI."""

from math import pi

import tensyl as ts

volume = pi * 1.5**2 * 4 + 4 * pi * 1.5**3 / 3
metal = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700)
skin = ts.prepare(ts.Skin(thickness=0.003, material=metal))


def draw(radius, *, divisions=20):
    length = volume / (pi * radius**2) - 4 * radius / 3
    wall = ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.027,
        side="inward",
        stringers=ts.Ribs(width=0.002, pitch=2 * pi * radius / 150),
        rings=ts.Ribs(width=0.002, pitch=length / 30),
        material=metal,
    )

    def head(end):
        return ts.Shell(
            surface=ts.EllipsoidalHead(radius=radius, depth=radius, end=end),
            section=skin,
            elements=divisions,
            cluster="end" if end == "start" else "start",
        )

    return ts.Assembly(
        {
            "aft": head("start"),
            "barrel": ts.Shell(
                surface=ts.Cylinder(radius, length),
                section=ts.prepare(wall),
                elements=2 * divisions,
                cluster="both",
            ),
            "forward": head("end"),
        }
    ).prepare()


radius = ts.DesignVariable(name="radius", value=1.5, step=1e-5, build=draw)
tank = radius.model
proof = ts.Case(name="proof", pressure=180000)
tip = ts.Probe("barrel", "axial_stress", u=0.5, member="stringer", fiber="inward")
response = tank.solve(proof).linearize({"tip": tip}, wrt=(radius, "pressure"))
vacuum = ts.Case(name="vacuum", pressure=-80000)
limit = tank.buckling(vacuum, orders=range(81), rtol=1e-6, tolerance=1e-9)
critical = limit.linearize(wrt=radius)
print("Mass and capacity derivatives", radius.mass_gradient, radius.volume_gradient)
print("Stringer tip derivatives", response.gradient("tip"))
print("Order and vacuum multiplier derivative", critical.order, critical.gradient["radius"])
