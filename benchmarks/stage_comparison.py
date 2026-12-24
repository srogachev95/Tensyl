"""Match the independent full-circumference fixtures in validation/scripts/stage_reference.py."""

import numpy as np

import tensyl as ts


def solve(n):
    skin = ts.prepare(ts.Skin(thickness=0.01, material=ts.IsotropicMaterial(70e9, 0.3)))
    clamp = ts.Edge.clamped()

    def shell(surface, elements=n):
        return ts.Shell(surface=surface, section=skin, elements=elements)

    b = ts.Assembly({"b": shell(ts.Cylinder(1.0, 2.0))}, rings={})
    m = b.prepare(supports={"b.start": clamp, "b.end": ts.Edge()})
    s = m.solve(
        ts.Case(
            name="pressure", walls={"b": 100000.0}, ends={"b.start": "wall_only", "b.end": "closed"}
        ),
        geometry="linear",
    )
    print(
        n,
        "pressure",
        s.at("b", u=1.0).axial,
        s.at("b", u=0.5).radial,
        s.connection("b.start").reaction[0, 0] * 2 * np.pi,
    )
    m = ts.Assembly({"cap": shell(ts.SphericalCap(1.0, half_angle_rad=0.4))}, rings={}).prepare(
        supports={"cap.end": clamp}
    )
    s = m.solve(
        ts.Case(name="cap", walls={"cap": 1e5}, ends={"cap.end": "wall_only"}), geometry="linear"
    )
    print(
        n,
        "cap",
        s.at("cap", u=0.0).axial,
        s.at("cap", u=0.5).radial,
        s.connection("cap.end").reaction[0, 0] * 2 * np.pi,
    )
    tube = shell(ts.Cylinder(1.0, 1.0), n // 2)
    cone = shell(ts.ConicalFrustum(1.0, 0.7, 0.7), n // 2)
    m = ts.Assembly(
        {"lower": tube, "upper": tube, "cone": cone},
        rings={"ring": ts.Ring("lower.end", "upper.start", "cone.start")},
    ).prepare(supports={"lower.start": clamp, "upper.end": ts.Edge(), "cone.end": ts.Edge()})
    s = m.solve(
        loads=[ts.Action("upper.end", axial=-2e5), ts.Action("cone.end", axial=-1e5)],
        geometry="linear",
    )
    print(
        n,
        "junction",
        s.at("lower", u=1.0).axial,
        s.at("lower", u=1.0).radial,
        s.connection("lower.start").reaction[0, 0] * 2 * np.pi,
    )
    m = b.prepare(supports={"b.start": clamp, "b.end": ts.Edge(radial=True, circumferential=True)})
    v = m.capability(ts.Action("b.end", axial=-4e7), method="linear", orders=range(23))
    print(n, "linear buckling", v.prediction, [m.order for m in v.modes], v.diagnostic, flush=True)


if __name__ == "__main__":
    for n in (16, 32, 64):
        solve(n)
