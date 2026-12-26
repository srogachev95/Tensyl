"""Follow a spherical cap with one short doubler past its first turning point."""

import tensyl as ts
from tensyl.shells.system.compact import Fit

from .study import emit


def specimen(elements, order, degree):
    material = ts.IsotropicMaterial(70e9, 0.3)
    land = ts.Land(
        wall=ts.Wall(ts.Sheet(0.00205, material)), count=1, span=0.25, start=0.30, end=0.85
    )
    cap = ts.Shell(
        surface=ts.SphericalCap(1.0, half_angle_rad=0.16),
        wall=ts.Wall(ts.Sheet(0.002, material)),
        elements=elements,
        regions=(land,),
    )
    base = ts.Assembly({"cap": cap}, rings={}).prepare(supports={"cap.end": ts.Edge.clamped()})
    return base.fourier(range(order + 1), enrichment=Fit(stock=degree, panel=degree, sharp=False))


def trial(elements, order, degree):
    """Rebuild both sides of the bracket from zero in each fixed space."""
    model = specimen(elements, order, degree)
    test = ts.DeltaPressure(
        target="cap", through=-400000, ends={"cap.end": "wall_only"}, reaction="cap.end"
    )
    run = model.capability(test, orders=model.orders, steps=2, continuation=3)
    return dict(
        elements=elements,
        order=order,
        degree=degree,
        columns=model.width,
        status=run.status,
        diagnostic=run.diagnostic,
        critical_pa=run.critical,
        bound_pa=run.bound,
        last_stable_pa=run.last_stable.load if run.last_stable else None,
        bracket_pa=run.bracket,
        findings=run.findings,
        rejected=run.rejected,
        samples=len(run.history),
        turns_pa=[p.load for p in run.turns],
        modes=[
            dict(order=m.order, work=m.work, residual=m.residual, peak=m.peaks["cap"])
            for m in run.modes
        ],
    )


if __name__ == "__main__":
    for n in (3, 5, 7, 9):
        emit(**trial(5, n, 4))
    emit(**trial(5, 7, 5))
    for elements in (10, 20):
        emit(**trial(elements, 7, 4))
