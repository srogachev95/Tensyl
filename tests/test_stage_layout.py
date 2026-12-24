"""A physically shared face is counted once mechanically and twice with opposite signs."""

import numpy as np
import pytest

import tensyl as ts


def shell(surface):
    mat = ts.IsotropicMaterial(E=70e9, nu=0.3, density=2700)
    return ts.Shell(
        surface=surface, section=ts.prepare(ts.Skin(thickness=0.01, material=mat)), elements=4
    )


def stage(reverse=False):
    a = shell(ts.EllipsoidalHead(radius=1.0, depth=0.5, end="start"))
    b = shell(ts.Cylinder(1.0, 2.0))
    c = shell(ts.EllipsoidalHead(radius=1.0, depth=0.5, end="end"))
    parts = {"aft": a, "first": b, "dome": a, "second": b, "front": c}
    return ts.Assembly(
        dict(reversed(list(parts.items()))) if reverse else parts,
        rings={
            "mount": ts.Ring("aft.end", "first.start"),
            "common": ts.Ring("first.end", "dome.end", "second.start"),
            "top": ts.Ring("second.end", "front.start"),
        },
        cavities={
            "aft": ts.Cavity("first", "aft", "dome"),
            "forward": ts.Cavity("dome", "second", "front"),
        },
    )


def test_stage_volume_orientation_and_isolation():
    for reverse in (True, False):
        a = stage(reverse)
        assert a.layout is not None
        assert a.layout.faces["aft"]["dome"] == -1
        assert a.layout.faces["forward"]["dome"] == 1
        assert a.layout.volumes["aft"] == pytest.approx(2 * np.pi, rel=1e-12)
        assert a.layout.volumes["forward"] == pytest.approx(8 * np.pi / 3, rel=1e-12)
        assert a.at("dome", u=0).x == pytest.approx(2)
        d = a.isolate("dome")
        assert d.layout is not None and d.layout.cuts == ("common",)
        assert not d.cavities and a.closed
        seg = a.isolate("dome", elements=slice(1, 3))
        assert seg.area > 0
        for u in [0.0, 0.3, 1.0]:
            assert seg.at("dome", u=u).radius == pytest.approx(a.at("dome", u=0.25 + u / 2).radius)


def test_reject_duplicate_and_open_boundaries():
    b = shell(ts.Cylinder(1.0, 2.0))
    with pytest.raises(ValueError, match="repeated"):
        ts.Assembly({"b": b}, rings={"a": ts.Ring("b.end"), "z": ts.Ring("b.end")})
    with pytest.raises(ValueError, match="open"):
        ts.Assembly({"b": b}, rings={}, cavities={"bad": ts.Cavity("b")})
    with pytest.raises(ValueError, match="positive semidefinite"):
        ts.Attachment(matrix=-np.eye(4))
