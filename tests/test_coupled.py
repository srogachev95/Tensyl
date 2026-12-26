"""End-resultant work, invariance, convergence and angle projection of the full tangent."""

import runpy
from pathlib import Path

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
R = 2.0
L = 16.0
T = 0.01
E = 70e9
METAL = ts.IsotropicMaterial(E, 0.33, density=2700, alpha=23e-6)
SECTION = ts.prepare(ts.Skin(thickness=T, material=METAL))
UNPRESSURIZED = ts.Case(name="dry")


def beam(elements=40):
    part = ts.Shell(surface=ts.Cylinder(R, L), section=SECTION, elements=elements)
    return ts.Assembly({"wall": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge())


@pytest.fixture(scope="module")
def coupled():
    return beam().fourier(orders=range(4))


def test_resultants_and_thin_tube_limits(coupled):
    moment = 1e6
    force = 1e5
    torque = 1e6

    def solve(load):
        return coupled.solve(UNPRESSURIZED, loads=[load], geometry="linear")

    r = solve(ts.BendingMoment(moment=moment))
    s = r.at("wall", u=0.5, theta=[0.0, np.pi / 2, np.pi])
    # Saint-Venant axial field away from the end boundary layers.
    np.testing.assert_allclose(
        s.membrane_force[:, 0],
        moment / (np.pi * R**2) * np.array([1.0, 0.0, -1.0]),
        rtol=5.0e-6,
        atol=1e-6,
    )
    # Compare the first-order deflection to a tube in pure bending.
    # Edge effects remain in the shell. I=pi R^3 t.
    assert r.amplitude(1)[-1, 1].real == pytest.approx(
        -moment * L**2 / (2 * E * np.pi * R**3 * T), rel=0.01
    )
    np.testing.assert_allclose(r.amplitude(2), 0.0, atol=1e-11)
    np.testing.assert_allclose(r.amplitude(0), 0.0, atol=1e-11)
    # The support's generalized moment includes the normal slope work.
    q = r.reactions[0]
    assert R * q[0, 1] - q[3, 1] == pytest.approx(-moment, rel=2e-9)
    r = solve(ts.LateralForce(force=force))
    q = r.reactions[0]
    assert q[2, 1] - q[4, 2] == pytest.approx(-force, rel=2e-9)
    assert R * q[0, 1] - q[3, 1] == pytest.approx(force * L, rel=2e-9)
    r = solve(ts.Torque(torque=torque))
    # Axis 2 on the shell is negative theta. The membrane limit omits
    # the smaller torsional curvature contribution of order (t/R)^2.
    state = r.at("wall", u=0.5, theta=0.0)
    assert state.membrane_force[2] == pytest.approx(-torque / (2 * np.pi * R**2), rel=2.0e-5)
    assert R * r.reactions[0, 4, 0] == pytest.approx(-torque, rel=2e-9)
    assert r.amplitude(0)[-1, 2] == pytest.approx(
        torque * L / (METAL.G * 2 * np.pi * R**2 * T), rel=2.0e-5
    )


def test_nonlinear_ovalization_rotation_and_order_refinement(coupled):
    def bent(model, load, angle=0.0):
        return model.solve(UNPRESSURIZED, loads=[ts.BendingMoment(moment=load, angle=angle)])

    small = bent(coupled, 1e5)
    twice = bent(coupled, 2e5)
    ratio = twice.amplitude(2)[-1, 1] / small.amplitude(2)[-1, 1]
    assert ratio.real == pytest.approx(4.0, rel=3e-4)
    angle = 0.537
    r = bent(coupled, 3.0e6)
    rotated = bent(coupled, 3.0e6, angle)
    for n in coupled.orders:
        np.testing.assert_allclose(
            rotated.amplitude(n),
            r.amplitude(n) * np.exp(-1j * n * angle),
            rtol=1.0e-6,
            atol=1.0e-10,
        )
    grid = np.linspace(0.05, 1.0, 11)[:, None]
    theta = np.linspace(0.0, 2 * np.pi, 17)
    original = r.at("wall", u=grid, theta=theta)
    moved = rotated.at("wall", u=grid, theta=theta + angle)
    assert moved.shape == (11, 17) and moved[1, 3].theta == theta[3] + angle
    np.testing.assert_allclose(moved.strain, original.strain, rtol=1.0e-6, atol=1.0e-12)
    np.testing.assert_allclose(
        moved.skin_stress(face="inward"),
        original.skin_stress(face="inward"),
        rtol=1.0e-6,
        atol=0.05,
    )
    fine = bent(beam(80).fourier(orders=range(5), angles=25), 3.0e6)
    # The ovalization amplitude converges more slowly than midspan N11.
    assert r.amplitude(2)[-1, 1].real == pytest.approx(fine.amplitude(2)[-1, 1].real, rel=0.005)
    for state in (r, fine):
        assert state.residual < 1e-8 and state.positive_definite
        assert state.at("wall", u=0.5, theta=np.pi).membrane_force[0] == pytest.approx(
            -244980, rel=0.0003
        )


def test_angular_projection_matches_residual_derivative(coupled):
    from tensyl.shells.element import harmonics

    rng = np.random.default_rng(123)
    args = coupled.base._args(
        ts.Case(name="hot", pressure=1.0e5, caps=True, delta_temperature=37.0), 1.0
    )
    u = rng.normal(scale=0.001, size=(40, 12 * coupled.width))
    v = rng.normal(size=u.shape)
    phi = coupled._phi
    _, H = harmonics.derivatives(u, *args, phi=phi)
    np.testing.assert_allclose(H, H.swapaxes(-1, -2), atol=1.0e-5, rtol=1.0e-10)
    exact = H @ v[..., None]
    h = 1.0e-6
    diff = (
        harmonics.residual(u + h * v, *args, phi=phi)
        - harmonics.residual(u - h * v, *args, phi=phi)
    ) / (2 * h)
    assert np.linalg.norm(diff - exact[..., 0]) / np.linalg.norm(diff) < 1.0e-8


def test_closed_meridian_and_pressure_preload(coupled):
    pressure = ts.Case(name="pressurized", pressure=1e5, caps=True)
    head = ts.Assembly(
        {
            "cap": ts.Shell(
                surface=ts.EllipsoidalHead(radius=2.0, depth=1.0, end="end"),
                section=SECTION,
                elements=40,
            )
        }
    ).prepare(start=ts.Edge.clamped())
    expected = head.solve(pressure)
    cap = head.fourier(orders=range(4)).solve(pressure)
    np.testing.assert_allclose(cap.amplitude(0), expected.displacements, atol=1.0e-11)
    np.testing.assert_allclose(cap.amplitude(1), 0.0, atol=1.0e-11)
    with pytest.raises(ValueError, match="pole"):
        cap.at("cap", u=1.0, theta=0.0)
    preload = coupled.base.solve(pressure)
    loads = [ts.LateralForce(force=1e5)]
    final = coupled.solve(pressure, initial=preload, loads=loads)
    again = coupled.solve(pressure, loads=loads, initial=final)
    assert again.iterations == 1
    assert abs(final.amplitude(1)[-1, 0]) < 1.0e-14
    np.testing.assert_allclose(
        final.at("wall", u=0.4, theta=[0.0, np.pi]).membrane_force[:, 1], 2.0e5, rtol=1.0e-4
    )
    np.testing.assert_allclose(
        final.amplitude(1), coupled.solve(pressure, loads=loads, steps=3).amplitude(1), atol=1.0e-10
    )


def test_repeated_sector_matches_full_period():
    base = beam(12)
    sector = base.fourier(orders=[0, 2, 4])
    assert sector.repeats == 2 and sector.angles == 9
    full = base.fourier(orders=range(5))
    loads = [ts.RingLoad(order=2, sine=(0.0, 100.0, 0.0))]
    a = sector.solve(UNPRESSURIZED, loads=loads)
    b = full.solve(UNPRESSURIZED, loads=loads)
    for n in sector.orders:
        np.testing.assert_allclose(a.amplitude(n), b.amplitude(n), atol=1.0e-10, rtol=1.0e-6)
    np.testing.assert_allclose(b.amplitude(1), 0.0, atol=1.0e-11)


def test_invalid_support_or_angular_coverage(coupled):
    for orders in ((1, 2), (0,)):
        with pytest.raises(ValueError, match="zero"):
            coupled.base.fourier(orders=orders)
    with pytest.raises(ValueError, match="angles"):
        coupled.base.fourier(orders=[0, 2, 3], angles=6)
    with pytest.raises(ValueError, match="cap"):
        coupled.solve(
            ts.Case(name="p", pressure=10.0, caps=True), loads=[ts.BendingMoment(moment=1.0e4)]
        )
    with pytest.raises(ValueError, match="order 4"):
        coupled.solve(UNPRESSURIZED, loads=[ts.RingLoad(order=4, cosine=(0, 1, 0))])
    with pytest.raises(ValueError, match="restrained"):
        coupled.solve(UNPRESSURIZED, loads=[ts.Torque(at="start", torque=1.0)])
    free = coupled.base.assembly.prepare(start=ts.Edge(), end=ts.Edge()).fourier(orders=[0, 1])
    with pytest.raises(ValueError, match="lateral"):
        free.solve(UNPRESSURIZED, loads=[ts.LateralForce(force=1.0)])


def test_example():
    out = runpy.run_path(
        str(Path(__file__).resolve().parents[1] / "docs/examples/scripts/bending.py")
    )
    assert out["state"].shape == (41, 72)


def test_matrix_free_projection_and_pole_work(coupled):
    from tensyl.shells.analysis.matrix_free import CoupledTangent
    from tensyl.shells.system.band import multiply

    cap = ts.Assembly({"sphere": ts.Shell(surface=ts.Sphere(2.0), section=SECTION, elements=40)})
    head = cap.prepare().fourier(orders=range(4)).solve(ts.Case(name="closed", pressure=1e4))
    beam = coupled.solve(UNPRESSURIZED, loads=[ts.BendingMoment(moment=3.0e6)])
    rng = np.random.default_rng(9876)
    for state in (head, beam):
        op = CoupledTangent(state, range(4))
        v = rng.normal(size=op.shape[0])
        w = rng.normal(size=op.shape[0])

        def independent(x, op=op):
            physical = op.metric.expand(x)
            # Congruence at the poles is already applied to the direct tangent.
            physical[~op.metric.free] = 0.0
            return physical.ravel()

        v_work = independent(v) @ multiply(state._tangent, independent(w))
        assert v @ (op @ w) == pytest.approx(v_work, rel=5.0e-10)
        assert w @ (op @ v) == pytest.approx(v_work, rel=5.0e-10)
        op.prepare()
        assert op._action is not None
        assert v @ (op @ w) == pytest.approx(v_work, rel=5.0e-10)
    with pytest.raises(ValueError, match="every equilibrium order"):
        beam.stability(orders=[0, 1, 5])
    with pytest.raises(ValueError, match="angles"):
        beam.stability(orders=range(10), angles=12)


def test_matrix_free_pressure_sign_against_independent_order_search(coupled):
    ref = coupled.base.buckling(
        ts.Case(name="vacuum", pressure=-1e5, caps=True), orders=range(13), intervals=5, rtol=0.001
    )
    assert ref.factor is not None and ref.order == 3
    for f in (0.0, 0.85, 1.1):
        p = ts.Case(name="pressure", pressure=-1e5 * ref.factor * f, caps=True)
        r = coupled.solve(p)
        check = r.stability(orders=range(13))
        assert check.equilibrium_residual < 1e-8
        assert check.residual < 1e-7
        assert check.ratio == pytest.approx(1 - f, abs=0.001)
        if f:
            assert check.dominant_order == ref.order
            # A purely axisymmetric equilibrium leaves the orders uncoupled.
            direct = ref.modes[0].resolution()[0].half_wave
            wave = check.resolution()[0].half_wave
            assert wave is not None and direct is not None
            assert wave[1] == pytest.approx(direct[1], rel=1e-9)
        assert check.energy_fractions.sum() == pytest.approx(1.0)
        np.testing.assert_allclose(check.at(0.0), check.at(2.0 * np.pi), atol=1e-12)


def test_additional_orders_reveal_equilibrium_error_and_reduce_ritz_ratio(coupled):
    loads = [ts.BendingMoment(moment=3.0e6)]
    r = coupled.solve(UNPRESSURIZED, loads=loads)
    original = r.stability(orders=range(4))
    wide = r.stability(orders=range(13), angles=49)
    fine = coupled.base.fourier(orders=range(7)).solve(UNPRESSURIZED, loads=loads)
    refined = fine.stability(orders=range(13), angles=49)
    assert original.equilibrium_residual < 1e-8
    assert wide.equilibrium_residual > 1e-3
    assert refined.equilibrium_residual < wide.equilibrium_residual / 50.0
    assert wide.dominant_order == 4
    assert 0.0 < wide.ratio < original.ratio
    assert refined.ratio == pytest.approx(wide.ratio, rel=0.003)


def test_symmetry_breaking_under_combined_pressure_and_nonuniform_preload():
    m = beam(24)
    path = ts.Case(name="vacuum", pressure=-12000.0, caps=True)
    direction = ts.RingLoad(order=2, cosine=(0.0, 1000.0, 0.0))

    def study(highest):
        model = m.fourier(orders=range(0, highest + 1, 2))
        return model.buckling(
            path, preload_loads=[direction], orders=range(11), angles=41, intervals=2, rtol=0.002
        )

    coarse = study(2)
    assert coarse.status == "unresolved_equilibrium" and coarse.factor is None
    assert coarse.upper is not None
    assert max(s.equilibrium_residual for s in coarse.samples) > 0.1
    assert coarse.max_residual == max(s.solve_residual for s in coarse.samples) <= coarse.tolerance
    result = study(8)
    assert result.status == "bracketed" and result.factor is not None
    assert result.upper_check is not None and result.lower_work is not None
    assert result.lower_work > 0.0 > result.upper_check.ratio
    assert result.upper_check.dominant_order == 3
    q = result.upper_check.coefficients
    assert not q.flags.writeable
    theta = 0.48
    phi = np.array([1.0] + [f(n * theta) for n in range(1, 11) for f in (np.cos, np.sin)])
    np.testing.assert_allclose(q @ phi, result.upper_check.at(theta), atol=1e-14)
    assert result.upper is not None and result.upper - result.lower <= 0.002 * result.upper
    assert result.upper_state is not None
    assert result.upper_state.loads == (direction,) and result.lower_state.loads == (direction,)
    # Refining the equilibrium leaves the bracket close to the
    # independent-order loss without the small ring preload.
    plain = m.buckling(path, orders=range(11), intervals=2, rtol=0.002)
    assert plain.factor is not None
    assert result.factor == pytest.approx(plain.factor, rel=0.01)


def test_increasing_ring_load_only():
    model = beam(12).fourier(orders=[0, 2, 4])
    with pytest.raises(ValueError, match="nonzero"):
        model.buckling(UNPRESSURIZED, orders=[0, 2, 4])
    result = model.buckling(
        UNPRESSURIZED,
        orders=[0, 2, 4],
        intervals=1,
        loads=[ts.RingLoad(order=2, sine=(0.0, 5.0, 0.0))],
        max_factor=2.0,
    )
    assert result.status == "no_loss_sampled" and result.factor is None
    assert result.lower_state.loads == (ts.RingLoad(order=2, sine=(0.0, 10.0, 0.0)),)


def test_zero_mode_is_not_lost_to_a_well_resolved_second_eigenvalue():
    from scipy.sparse import diags

    from tensyl.shells.analysis.matrix_free import extremal_vector

    spectrum = np.r_[0.0, np.linspace(0.03, 1.8, 359)]
    start = np.random.default_rng(1343).standard_normal(len(spectrum))
    # An exact null mode with a separated positive second eigenvalue
    # reproduces the relative stopping issue at a simple shell fold.
    for sign in (-1.0, 1.0):
        op = diags(sign * spectrum)
        v = extremal_vector(
            op, largest=sign < 0, scale=1.0, start=start, tolerance=1e-7, max_iterations=200
        )
        assert abs(v[0]) == pytest.approx(1.0, abs=1.0e-10)
        assert abs(v @ (op @ v)) < 1.0e-12


def test_previous_tensile_mode_cannot_hide_a_lower_compression_mode():
    from tensyl.shells.analysis.matrix_free import CoupledTangent

    model = beam(6).fourier(orders=(0, 2))
    tension = model.solve(ts.Case(name="tension", axial_force=2e6))
    prior = tension.stability(orders=range(7))
    compression = model.solve(ts.Case(name="compression", axial_force=-2e6))
    tangent = CoupledTangent(compression, range(7))
    warm = tangent.minimum(near=prior)
    cold = tangent.minimum()
    assert prior.dominant_order == 6 and warm.dominant_order == cold.dominant_order == 4
    assert tangent.work(prior) > cold.ratio
    assert warm.bound is not None and warm.bound < cold.ratio
    assert warm.ratio == pytest.approx(cold.ratio, abs=1e-7)
    assert warm.residual < 1e-7


def test_four_pad_stage_sign_and_sparse_ratio_agree_with_dense_tangent_ratio():
    from scipy.linalg import eigvalsh
    from scipy.sparse.linalg import eigsh

    from tensyl.shells.analysis.spectrum import Spectrum
    from tests.test_pads import sleeve

    # Pad springs act on relative motions at the offset joint. Keep
    # those coordinates in both members of the constrained pencil.
    stage, _ = sleeve(0.23)
    model = stage.fourier(range(3))
    reference = Spectrum(model.solve()).block(0).K
    for force, positive in ((-1e6, True), (-10e6, False)):
        state = model.solve(loads=[ts.Action("b.end", axial=force)])
        current = Spectrum(state).block(0).K
        ratio = eigvalsh(current.toarray(), reference.toarray(), subset_by_index=(0, 0))[0]
        iterative = eigsh(
            current,
            M=reference,
            k=1,
            which="SA",
            v0=np.random.default_rng(150).standard_normal(current.shape[0]),
            return_eigenvectors=False,
            tol=1e-10,
        )
        assert iterative[0] == pytest.approx(ratio, abs=1e-7)
        assert bool(ratio > 0) is positive
        assert state.stability(orders=range(3)).positive_definite is positive
