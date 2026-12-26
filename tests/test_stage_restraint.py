"""Compare installed and isolated equilibria and the derivative at the cuts."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tests.test_stage_fluids import tank
from tests.test_stage_mechanics import tube


def test_shared_head_keeps_preload():
    m = tank().prepare(supports={"base": ts.Edge.clamped()})
    case = ts.Case(name="proof", cavities={"a": 1e5, "b": 2e5})
    s = m.solve(case)
    d = m.extract("dome", state=s, orders=range(4))
    frozen = d.restraint
    assert frozen.cuts == ("common",)
    assert np.linalg.norm(frozen.force) > 0
    ref = d.solve()
    np.testing.assert_allclose(ref.q, s.q[frozen.index], atol=1e-13)
    assert ref.at("dome", u=0.1).pressure == pytest.approx(1e5)
    change = ts.Action("common", axial=100.0)
    u = m.solve(case, loads=[change], initial=s)
    e = d.solve(loads=[change])
    a = u.q[frozen.index] - ref.q
    assert np.linalg.norm(e.q - ref.q - a) < 1e-5 * np.linalg.norm(a)
    np.testing.assert_allclose(e.connection("common").balance(), 0.0, atol=1e-4)
    v = d.capability(
        ts.DeltaPressure(
            target="dome", through=-1000.0, ends={"common": "wall_only"}, reaction="common"
        ),
        orders=range(4),
        steps=1,
    )
    assert v.bound == -1000
    with pytest.raises(ValueError, match="Incompatible"):
        d.solve(case)
    fuel = ts.Case(
        name="fuel",
        acceleration=10.0,
        cavities={"a": ts.Fill(density=750, level=0.5, ullage_pressure=1.0e5)},
    )
    with pytest.raises(ValueError, match="explicit pressure"):
        m.extract("dome", state=m.solve(fuel))


def test_bridge_between_two_cuts():
    b = tube()
    m = ts.Assembly(
        {"a": b, "b": b, "parallel": b},
        rings={
            "left": ts.Ring("a.end", "b.start", "parallel.start"),
            "right": ts.Ring("b.end", "parallel.end"),
        },
    ).prepare(supports={"a.start": ts.Edge.clamped()})
    r = m.extract("b")
    i, j = (r.coordinates.rings[k][0] for k in ("left", "right"))
    # Parallel barrel per radian in the undeformed state, nu=0.
    assert r.restraint.matrix()[i, j] == pytest.approx(-0.01 * 70e9 / 2, rel=1e-9)
    for n in (0, 1):
        model = m if n == 0 else m.fourier([0, 1])
        d = model.extract("b")
        load = ts.Action("right", axial=1e3, order=n)
        x = model.solve(loads=[load])
        y = d.solve(loads=[load])
        np.testing.assert_allclose(y.q, x.q[d.restraint.index], rtol=1e-5, atol=1.0e-11)
