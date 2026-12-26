import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700)
skin = ts.Wall(ts.Sheet(0.003, metal))
grid = ts.orthogrid(
    skin=0.002,
    total_height=0.027,
    side="inward",
    stringers=ts.Rib(width=0.002, pitch=0.1),
    rings=ts.Rib(width=0.002, pitch=0.15),
    material=metal,
)


def head(end):
    return ts.Shell(
        surface=ts.EllipsoidalHead(radius=1.5, depth=1.5, end=end),
        wall=skin,
        elements=40,
        cluster="end" if end == "start" else "start",
    )


tank = ts.Assembly(
    {
        "aft": head("start"),
        "barrel": ts.Shell(surface=ts.Cylinder(1.5, 4.0), wall=grid, elements=80, cluster="both"),
        "forward": head("end"),
    }
).prepare()

fill = tank.solve(ts.Case(name="fill", pressure=80000))
center = fill.at("barrel", u=0.5)
tip = center.rib_stress()[0, 0]
print("Hoop force per length", center.membrane_force[1])
print("Stringer tip stress", tip)
peaks = fill.strength()
print("Peak sampled von Mises stress", peaks.filter(quantity="von_mises")["value"].max())

vacuum = ts.Case(name="external", pressure=-80000)
limit = tank.buckling(vacuum, orders=range(81), tolerance=1e-8)
print(limit.status, limit.factor, limit.order, limit.max_residual)
for mode in limit.modes:
    barrel = mode.resolution()[1]
    print(barrel.part, barrel.participation, barrel.findings)
