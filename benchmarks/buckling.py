"""Refine a two-head pressure vessel. Lengths in inches, pressure and E in psi."""

from time import perf_counter

import tensyl as ts


def vessel(head_elements: int, barrel_elements: int):
    plate = ts.Skin(thickness=0.2, material=ts.IsotropicMaterial(10.6e6, 0.33))
    section = ts.prepare(plate)
    aft = ts.EllipsoidalHead(radius=165.0, depth=82.5, end="start")
    forward = ts.EllipsoidalHead(radius=165.0, depth=82.5, end="end")
    return ts.Assembly(
        {
            "aft": ts.Shell(surface=aft, section=section, elements=head_elements),
            "barrel": ts.Shell(
                surface=ts.Cylinder(165.0, 140.0), section=section, elements=barrel_elements
            ),
            "forward": ts.Shell(surface=forward, section=section, elements=head_elements),
        }
    )


def run():
    for head, barrel in ((48, 74), (96, 148), (144, 222)):
        start = perf_counter()
        model = vessel(head, barrel).prepare()
        print(f"{model}, setup {perf_counter() - start:.3f} s")
        for pressure in (50.0, -1.0):
            start = perf_counter()
            result = model.buckling(
                ts.Case(name="test", pressure=pressure), orders=range(161), intervals=6, rtol=5.0e-5
            )
            elapsed = perf_counter() - start
            assert result.upper is not None
            print(
                f"{elapsed:.3f} s, {len(result.samples)} equilibria, "
                f"{len(result.rejected)} rejected steps, "
                f"p = {pressure * result.lower:.7f} to {pressure * result.upper:.7f}, "
                f"orders {[m.order for m in result.modes]}"
            )


if __name__ == "__main__":
    run()
