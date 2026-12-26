"""Dimension changes at a fixed reference and section partial derivatives."""

import numpy as np
import pytest

import tensyl as ts

AL = ts.IsotropicMaterial(70.0e9, 0.33, density=2700.0, alpha=23.0e-6)
SHEET = ts.Wall(ts.Sheet(0.003, AL))
GRID = ts.orthogrid(
    skin=0.003,
    total_height=0.025,
    material=AL,
    side="inward",
    stringers=ts.Rib(width=0.002, pitch=0.09),
    rings=ts.Rib(width=0.0025, pitch=0.12),
)


@pytest.mark.parametrize("wall", [SHEET, GRID, ts.Wall(*reversed(GRID.layers))])
def test_partial_derivatives_against_rebuilt_general_sections(wall):
    section = wall
    all_derivatives = section.derivatives()
    assert all_derivatives.keys() == section.dimensions.keys()
    for name, x in section.dimensions.items():
        d = all_derivatives[name]
        h = (x or SHEET.dimensions["skin_thickness"]) * 1.0e-4
        plus = section.resize(**{name: x + h})
        minus = section.resize(**{name: x - h})

        assert plus.thermal is not None and minus.thermal is not None and d.thermal is not None

        def fd(a, b, h=h):
            return (a - b) / (2 * h)

        # Nominally zero derivatives may have rounding noise after dividing
        # nearly equal stiffnesses by a sub-micrometer drawing increment.
        for actual, expected in [
            (d.abd, fd(plus.abd, minus.abd)),
            (d.faces, fd(plus.faces, minus.faces)),
            (
                d.thermal,
                fd(plus.thermal, minus.thermal),
            ),
        ]:
            np.testing.assert_allclose(
                actual, expected, rtol=3.0e-8, atol=5.0e-11 * max(1, np.max(abs(actual)))
            )
        assert d.areal_mass == pytest.approx(fd(plus.areal_mass, minus.areal_mass), rel=3.0e-8)
        assert not d.abd.flags.writeable and not d.faces.flags.writeable
    if wall is SHEET:
        d = all_derivatives["skin_thickness"]
        np.testing.assert_allclose(
            d.abd[3:, 3:], 3 * section.D / wall.dimensions["skin_thickness"], rtol=1e-14
        )
    else:
        # Extra blade width occupies only the part not covered by the crossing ribs.
        d = all_derivatives["stringer_width"]
        assert d.areal_mass == pytest.approx(2700 * (0.025 - 0.003) / 0.09 * (1 - 0.0025 / 0.12))


def test_resize_updates_height_and_preserves_unknowns():
    assert GRID.resize(web_height=0.023).height == pytest.approx(0.026)
    assert GRID.height == pytest.approx(0.025)
    unknown = ts.Wall(ts.Sheet(0.003, ts.IsotropicMaterial(70e9, 0.33)))
    assert all(d.areal_mass is None and d.thermal is None for d in unknown.derivatives().values())
    opaque = ts.Section(SHEET.abd)
    assert opaque.dimensions == {}
    with pytest.raises(ValueError, match="drawing"):
        opaque.derivatives()
    with pytest.raises(ValueError, match="dimension"):
        unknown.resize(thickness=0.002)
    with pytest.raises(ValueError, match="web_height"):
        GRID.resize(web_height=-0.1)


def test_fixed_meridian_replacement_and_mass():
    pytest.importorskip("numba")
    joint = ts.Joint("a", "b.1")
    model = ts.Assembly(
        {
            k: ts.Shell(surface=ts.Cylinder(2.0, 1.5), wall=wall, elements=4)
            for k, wall in zip(("a", "b.1"), (GRID, SHEET), strict=True)
        }
    ).prepare(start=ts.Edge(), end=ts.Edge(), supports={joint: ts.Edge.clamped()})
    dims = model.dimensions
    assert len(dims) == 9
    gradient = model.mass_gradient()
    assert list(gradient) == list(dims)
    assert gradient["b.1.skin_thickness"] == pytest.approx(2.0 * np.pi * 2.0 * 1.5 * 2700.0)
    changed = model.resize({"a.ring_width": 0.002, "b.1.skin_thickness": 0.004})
    assert changed.supports == model.supports and changed._mesh.shape is model._mesh.shape
    assert changed.assembly.mass is not None and model.assembly.mass is not None
    assert changed.assembly.mass - model.assembly.mass == pytest.approx(
        0.001 * gradient["b.1.skin_thickness"] - 0.0005 * gradient["a.ring_width"]
    )
    assert model.dimensions == dims
    with pytest.raises(ValueError, match="Unknown dimension"):
        model.resize({"a.unknown": 0.0})
