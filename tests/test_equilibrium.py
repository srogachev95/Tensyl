"""Independent membrane limits and end-work checks for nonlinear equilibrium."""

import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")
AL = ts.IsotropicMaterial(10.6e6, 0.33, density=0.102, alpha=1.0e-5)
SKIN = ts.prepare(ts.Skin(thickness=0.2, material=AL))
R = 165.0
AREA = 2 * np.pi * R * 0.2


def part(surface, n=64, section=SKIN):
    return ts.Shell(surface=surface, section=section, elements=n)


def barrel(n=64):
    return ts.Assembly({"wall": part(ts.Cylinder(R, 330.0), n)})


def heads(n=32):
    return ts.Assembly(
        {
            key: part(ts.EllipsoidalHead(radius=R, depth=82.5, end=key), n)
            for key in ("start", "end")
        }
    )


def test_sphere_expansion_poles_and_pressure_reversal():
    model = ts.Assembly({"sphere": part(ts.Sphere(R))}).prepare()
    for pressure in (2.0, -2.0):
        s = model.solve(ts.Case(name="p", pressure=pressure), geometry="linear")
        state = s.at("sphere", u=[0.0, 0.5, 1.0])
        expansion = pressure * R**2 * (1.0 - AL.nu) / (2 * 0.2 * AL.E)
        # Classical membrane theory neglects the bending energy of dilation.
        assert state.radial[1] == pytest.approx(expansion, rel=2.0e-6)
        assert state.axial[2] - state.axial[0] == pytest.approx(2 * expansion, rel=2.0e-6)
        np.testing.assert_allclose(state.membrane_force[:, :2], pressure * R / 2, rtol=3.0e-6)
        assert s.iterations == 1 and s.positive_definite
    assert model.solve(ts.Case(name="p", pressure=20.0)).at("sphere", u=0.5).radial > 0.0


def test_ellipsoidal_equator_matches_membrane_limit_and_independent_nonlinear_study():
    p = 20.0
    model = heads().prepare()
    case = ts.Case(name="operating", pressure=p)
    linear = model.solve(case, geometry="linear").at("start", u=1.0)
    # Hoop force at the equator is -pR for a 2:1 oblate spheroid.
    np.testing.assert_allclose(linear.membrane_force[:2], [p * R / 2, -p * R], rtol=2.0e-3)
    base = model.solve(case)
    refined = heads(64).prepare().solve(case, steps=3)
    state = refined.at("start", u=1.0)
    # Independently implemented reflected half-shell in polar coordinates
    # with symbolic element derivatives, 128 elements per half.
    assert float(state.strain[1]) == pytest.approx(-0.001754830582, rel=2.0e-6)
    assert base.at("start", u=1.0).radial == pytest.approx(float(state.radial), rel=3.0e-5)
    assert state.strain[1] > linear.strain[1]
    np.testing.assert_allclose(
        state.displacement, refined.at("end", u=0.0).displacement, atol=1.0e-13
    )
    assert refined.residual < 1.0e-8 and refined.correction < 1.0e-8
    assert not refined.displacements.flags.writeable
    with pytest.raises(ts.ConvergenceError, match="step"):
        model.solve(case, max_iterations=1)


def test_sealed_open_cut_carries_thrust_exactly_once():
    assembly = barrel()
    model = assembly.prepare(start=ts.Edge(), end=ts.Edge())
    case = ts.Case(name="closed ends", pressure=10.0, caps=True)
    state = model.solve(case, geometry="linear").at("wall", u=0.5)
    np.testing.assert_allclose(state.membrane_force[:2], [825.0, 1650.0], rtol=3.0e-6)
    zero = model.solve(replace(case, axial_force=-np.pi * R**2 * 10.0), geometry="linear")
    assert abs(zero.at("wall", u=0.5).membrane_force[0]) < 0.01
    with pytest.raises(ValueError, match="caps"):
        model.solve(replace(case, caps=False))
    with pytest.raises(ValueError, match="caps"):
        heads().prepare().solve(case)


def test_force_displacement_reciprocity_and_end_reactions():
    assembly = barrel()
    fixed = ts.Edge(axial=True)
    loaded = assembly.prepare(start=fixed, end=ts.Edge())
    held = assembly.prepare(start=fixed, end=fixed)
    tension = 2.0e5
    s = loaded.solve(ts.Case(name="force", axial_force=tension), tolerance=1.0e-10)
    growth = float(s.at("wall", u=1.0).axial)
    assert growth == pytest.approx(tension * 330 / (AL.E * AREA), rel=1.0e-3)
    reaction = held.solve(ts.Case(name="move", extension=growth), tolerance=1.0e-10)
    np.testing.assert_allclose(reaction.reactions[:, 0], [-tension, tension], rtol=1.0e-7)
    np.testing.assert_allclose(reaction.displacements, s.displacements, rtol=1.0e-7, atol=1.0e-10)
    with pytest.raises(ValueError, match="axial=True"):
        loaded.solve(ts.Case(name="imposed", extension=-0.5))
    with pytest.raises(ValueError, match="held"):
        held.solve(ts.Case(name="force", axial_force=30.0))


def test_zero_load_and_warm_thermal_restarts():
    model = heads().prepare()
    free = model.solve(ts.Case(name="zero"))
    np.testing.assert_array_equal(free.displacements, 0.0)
    assert free.residual == 0.0
    thermal = ts.Case(name="warm", delta_temperature=60.0)
    result = model.solve(thermal)
    assert result.at("start", u=1.0).strain[1] == pytest.approx(0.0006, rel=1.0e-4)
    assert model.solve(thermal, initial=result).iterations == 1
    assert model.solve(free.case, initial=result).residual < 1.0e-8
    with pytest.raises(ValueError, match="same prepared"):
        heads().prepare().solve(thermal, initial=result)
    with pytest.raises(ValueError, match="unique"):
        model.solve_many([thermal, thermal])


def test_joined_grid_and_batched_queries():
    wall = ts.Orthogrid(
        skin_thickness=0.197,
        total_height=2.803,
        stringers=ts.Ribs(width=0.35, pitch=8.7),
        rings=ts.Ribs(width=0.35, pitch=18.0),
        material=AL,
        side="inward",
    )
    ends = heads(20).parts
    model = ts.Assembly(
        {
            "a": ends["start"],
            "b": part(ts.Cylinder(R, 330.0), 24, ts.prepare(wall)),
            "c": ends["end"],
        }
    ).prepare()
    cases = [ts.Case(name=f"p{p}", pressure=p) for p in (5.0, 7.0, 9.0)]
    results = model.solve_many(cases, warm_start=True)
    assert list(results) == ["p5.0", "p7.0", "p9.0"]
    from tensyl.shells.results.solution import Solution

    solution = results[cases[-1].name]
    assert isinstance(solution, Solution)
    state = solution.at("b", u=np.array([[0.0, 0.1], [0.5, 1.0]]))
    assert state.strain.shape == (2, 2, 3)
    assert state.recover().axial_force.shape == (2, 2, 2)
    np.testing.assert_allclose(
        state.displacement[0, 0], solution.at("a", u=1.0).displacement, atol=1.0e-13
    )
    np.testing.assert_allclose(
        solution.displacements, model.solve(cases[-1]).displacements, rtol=2.0e-6, atol=1.0e-8
    )
    assert state.part == "b"


def test_reject_ambiguous_load_paths_and_restraints():
    with pytest.raises(ValueError, match="start"):
        barrel().prepare()
    with pytest.raises(ValueError, match="pole"):
        heads().prepare(start=ts.Edge())
    with pytest.raises(ValueError, match="axial_force"):
        ts.Case(name="x", extension=0.1, axial_force=3.0)
    with pytest.raises(ValueError, match="open circular"):
        heads().prepare().solve(ts.Case(name="x", axial_force=3.0))
    with pytest.raises(ValueError, match="quadrature"):
        heads().prepare(quadrature=2)
    plate = ts.prepare(ts.Skin(thickness=0.1, material=ts.IsotropicMaterial(1.0e6, 0.3)))
    model = ts.Assembly({"s": part(ts.Sphere(5.0), section=plate)}).prepare()
    with pytest.raises(ValueError, match="thermal"):
        model.solve(ts.Case(name="heat", delta_temperature=1.0))


def test_vessel_walkthrough():
    script = Path(__file__).resolve().parents[1] / "docs/examples/scripts/vessel.py"
    state = runpy.run_path(str(script))["state"]
    assert state.membrane_force[50, 1] == pytest.approx(60_000.0, rel=2.0e-4)
    assert state.radial[0] < 0.0 < state.radial[50]


def test_new_sections_reuse_geometry_and_replace_all_material_data():
    original = heads(n=20)
    model = original.prepare(quadrature=6)
    case = ts.Case(name="proof", pressure=12.0, delta_temperature=10.0)
    before = model.solve(case, geometry="linear")
    changed = ts.prepare(ts.Skin(thickness=0.25, material=replace(AL, E=11.2e6, alpha=1.4e-5)))
    alternate = model.with_sections({"end": changed})
    assert alternate._mesh.shape is model._mesh.shape
    assert alternate._mesh.weights is model._mesh.weights
    assert alternate._mesh.abd is not model._mesh.abd
    assert alternate.assembly.mass == pytest.approx(1.125 * float(original.mass))
    assert alternate.assembly.parts["start"].section is SKIN
    rebuilt = ts.Assembly(
        {"start": original.parts["start"], "end": replace(original.parts["end"], section=changed)}
    ).prepare(quadrature=6)
    for geometry in ("linear", "nonlinear"):
        reference = rebuilt.solve(case, geometry=geometry)
        result = alternate.solve(case, geometry=geometry)
        np.testing.assert_allclose(
            result.displacements, reference.displacements, rtol=1e-11, atol=1e-13
        )
        np.testing.assert_allclose(
            result.at("end", u=0.0).moment,
            reference.at("end", u=0.0).moment,
            rtol=1e-11,
            atol=1e-12,
        )
    np.testing.assert_array_equal(
        model.solve(case, geometry="linear").displacements, before.displacements
    )
    with pytest.raises(ValueError, match="same prepared model"):
        alternate.solve(case, initial=before)
    with pytest.raises(KeyError, match="Unknown part"):
        model.with_sections({"missing": changed})
    no_expansion = ts.prepare(ts.Skin(thickness=0.21, material=replace(AL, alpha=None)))
    with pytest.raises(ValueError, match="thermal"):
        model.with_sections({"start": no_expansion}).solve(case)
