"""Interface evidence from membrane and torsion balance and perturbed virtual work."""

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")


def stepped(*, coupled=False):
    steel = ts.IsotropicMaterial(70e9, 0.0, density=2700)
    thick = ts.Wall(ts.Sheet(0.006, steel))
    thin = ts.Wall(ts.Sheet(0.002, steel))
    parts = {
        "thick": ts.Shell(surface=ts.Cylinder(1.0, 1.0), wall=thick, elements=5),
        "thin": ts.Shell(surface=ts.Cylinder(1.0, 1.0), wall=thin, elements=6),
    }
    if coupled:
        ply = ts.OrthotropicPlyMaterial(130.0e9, 9.0e9, 4.0e9, 0.25, 5.0e9, 4.0e9)
        law = ts.Wall(*[ts.Sheet(0.003, ply, angle=0.39), ts.Sheet(0.002, ply, angle=-0.7)])
        # Both ends of the last thin element may participate in a joint.
        parts["thin"] = ts.Shell(surface=ts.Cylinder(1.0, 0.1), wall=thin, elements=1)
        parts["laminate"] = ts.Shell(surface=ts.Cylinder(1.0, 0.5), wall=law, elements=4)
    return ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge())


@pytest.mark.parametrize("geometry", ["linear", "nonlinear"])
def test_jump_in_tangential_strain_transmits_same_axial_force(geometry):
    F = 200000.0
    s = stepped().solve(ts.Case(name="pull", axial_force=F), geometry=geometry)
    for part, u, t in [("thick", 1.0, 0.006), ("thin", 0.0, 0.002)]:
        edge = s.at(part, u=u)
        epsilon = edge.strain[0]
        # The resultant is work conjugate to Green strain in the nonlinear model.
        stretch = np.sqrt(1 + 2 * epsilon) if geometry == "nonlinear" else 1.0
        assert 2 * np.pi * stretch * edge.membrane_force[0] == pytest.approx(F, rel=2e-10)
        assert epsilon == pytest.approx(F / (2 * np.pi * stretch * t * 70e9), rel=2e-10)


def test_jump_in_shear_transmits_same_torque():
    T = 90000.0
    model = stepped().fourier(orders=(0, 1))
    s = model.solve(ts.Case(name="twist"), loads=[ts.Torque(torque=T)], geometry="linear")
    for part, u, t in [("thick", 1.0, 0.006), ("thin", 0.0, 0.002)]:
        state = s.at(part, u=u, theta=0.3)
        # Cylinder of unit radius, twist curvature = twice the shear.
        # Gt + 4Gt³/12 acts against the rotation gradient.
        assert state.strain[2] == pytest.approx(-T / (2 * np.pi * 35e9 * (t + t**3 / 3)), rel=1e-10)


def test_joint_second_variation_in_both_formulations():
    from tensyl.shells.element import harmonics
    from tensyl.shells.system.band import multiply
    from tensyl.shells.system.fourier import FourierTangent

    model = stepped(coupled=True)
    case = ts.Case(name="internal", pressure=6e4, caps=True)
    s = model.solve(case)
    op = FourierTangent(s)
    assert len(op.coefficients) == 7
    np.testing.assert_allclose(op.band(0), s._tangent, rtol=1e-11, atol=2e-5)
    m = model._mesh
    q = np.zeros((m.size, 3))
    q[:, 0] = s._q
    phys = s._local()
    # Direct cross products of the two deformed tangents at each face.
    for j in (5, 6):
        left = phys[j - 1, 6:]
        right = phys[j, :6]

        def normal(a):
            cross = np.cross([0, -a[4], 1 + a[2]], [1 + a[1], a[3], a[5]])
            return cross / np.linalg.norm(cross)

        np.testing.assert_allclose(normal(left), normal(right), atol=1e-14)
        if j == 6:  # Only the second interface has a shear-coupled laminate.
            assert abs(left[5] - right[5]) > 1e-8
        else:
            assert abs(left[5] - right[5]) < 1e-12

    rng = np.random.default_rng(451)
    for n in (1, 2, 7):
        v = rng.normal(size=q.shape)
        v[op.constraints(n).fixed] = 0.0
        v[:, 0] = 0.0
        complex_v = v[:, 1] - 1j * v[:, 2]
        predicted = 0.5 * np.vdot(complex_v, multiply(op.band(n), complex_v)).real
        phi = harmonics.basis((0, n), np.arange(29) * 2 * np.pi / 29)
        raw = q[m.indices].reshape(len(m.indices), -1)
        delta = v[m.indices].reshape(raw.shape)
        joint = m.joints.harmonic(raw, phi)
        args = model._args(case, 1.0)
        f, k = harmonics.derivatives(joint.local, *args, phi=phi)
        _, K = joint.pull(f, k)
        action = np.einsum("eij,ej->ei", K, delta)
        assert np.sum(action * delta) == pytest.approx(predicted, rel=1e-12)
        direct = harmonics.product(joint.local, joint.direct(delta), *args, phi=phi)
        implicit = joint.adjoint(direct, base_force=f, direction=delta)
        np.testing.assert_allclose(implicit, action, rtol=2e-11, atol=3e-5)


def test_harmonic_joint_energy_gradient_and_directional_tangent():
    from tensyl.shells.element import harmonics

    m = stepped(coupled=True)._mesh
    rng = np.random.default_rng(470)
    phi = harmonics.basis((0, 1, 4), np.arange(23) * 2 * np.pi / 23)
    q = rng.normal(scale=0.06, size=(len(m.indices), 60))
    v = rng.normal(size=q.shape)
    f = rng.normal(size=q.shape)
    k = rng.normal(size=q.shape + (60,))
    k = k + k.swapaxes(-1, -2)

    def response(x):
        joint = m.joints.harmonic(x, phi)
        p = joint.local
        kp = np.einsum("eij,ej->ei", k, p)
        energy = np.sum((f + 0.5 * kp) * p)
        return energy, *joint.pull(f + kp, k)

    h = 1e-6
    _, g, K = response(q)
    high, g1, _ = response(q + h * v)
    low, g0, _ = response(q - h * v)
    # Small-step central differences of a well-scaled polynomial and rational map.
    assert (high - low) / (2 * h) == pytest.approx(np.sum(g * v), rel=1e-8)
    np.testing.assert_allclose(
        (g1 - g0) / (2 * h), np.einsum("eij,ej->ei", K, v), rtol=1e-8, atol=1e-8
    )


def test_rotation_chart_and_coupled_angular_refinement():
    model = stepped()
    case = ts.Case(name="bend")
    assert model.solve(case).joints()["normal_gap"].item() == 0.0
    gaps = []
    for count in (2, 3):
        state = model.fourier(orders=range(count)).solve(
            case, loads=[ts.BendingMoment(moment=3e5), ts.LateralForce(force=3e4)]
        )
        row = state.joints(angles=80).row(0, named=True)
        assert row["x"] == 1.0 and row["left"] == "thick" and row["right"] == "thin"
        gaps.append(row["normal_gap"])
    # Resolving the first quadratic product reduces the mismatch in this load case.
    assert 0 < gaps[1] < 0.1 * gaps[0]
    report = state.stability(orders=range(4))
    assert len(report.resolution()) == 2
    with pytest.raises(ValueError, match="angles"):
        state.joints(angles=1)

    m = model._mesh
    raw = np.zeros((2, len(m.indices), 12))
    raw[1, 4, 8] = -1.0
    good, bad = m.joints.axis(raw).local
    assert np.isfinite(good).all() and not np.isfinite(bad).all()


def test_third_variation_of_twisted_joint_matches_directional_work():
    from dataclasses import replace

    from tensyl.shells.analysis._modal_gradient import work_gradient
    from tensyl.shells.system.band import multiply
    from tensyl.shells.system.fourier import FourierTangent

    model = stepped(coupled=True)
    s = model.solve(ts.Case(name="pressure", pressure=3e4, caps=True))
    rng = np.random.default_rng(53)
    n = 7
    v = rng.normal(size=len(s._q)) + 1j * rng.normal(size=len(s._q))
    v[FourierTangent(s).constraints(n).fixed] = 0.0

    def work(state):
        return np.vdot(v, multiply(FourierTangent(state).band(n), v)).real

    w, g, _, _, dp = work_gradient(s, n, v)
    assert w == pytest.approx(work(s), rel=1.0e-12)
    direction = rng.normal(size=len(v))
    direction[model._band.fixed] = 0.0
    h = 1.0e-6
    high = work(replace(s, q=s._q + h * direction))
    low = work(replace(s, q=s._q - h * direction))
    assert g @ direction == pytest.approx((high - low) / (2 * h), rel=1.0e-7)
    above, below = (
        work(replace(s, case=replace(s.case, pressure=s.case.pressure + sign * 100000)))
        for sign in (1, -1)
    )
    assert dp == pytest.approx((above - below) / 200000, rel=1e-7)


def test_longitudinal_edge_chart_limit_normals_and_orientation():
    from tensyl.shells.element.joint import EdgePlane

    at_rest = EdgePlane(np.zeros(8))
    assert np.linalg.matrix_rank(at_rest.jacobian) == 8
    # Physical transverse, normal, along-edge components. Only the
    # normal derivative is shared in the linearized transverse motion.
    jump = at_rest.jacobian[:6] - at_rest.jacobian[6:]
    assert np.linalg.matrix_rank(jump) == 2
    np.testing.assert_array_equal(jump[[1, 3, 4, 5]], 0)
    x = np.array([0.22, -0.13, 0.14, 0.38, 0.12, -0.24, -0.08, 0.37])
    y = EdgePlane(x).derivatives
    np.testing.assert_array_equal(y[0, 3:], y[1, 3:])
    assert abs(y[0, 1] - y[1, 1]) > 0.01
    # Global axial, radial, positive azimuth. Cross the actual two
    # deformed tangents, independently of the normal parameterization.
    edge = y[:, [5, 4, 3]] + [1, 0, 0]
    across = y[:, [2, 1, 0]] + [0, 0, 1]
    area = np.cross(across, edge)
    np.testing.assert_allclose(area[:, 1], (1 + y[:, 0]) * (1 + x[2]) - x[0] * y[:, 2])
    normals = area / np.linalg.norm(area, axis=1)[:, None]
    np.testing.assert_allclose(normals[0], normals[1], atol=1e-14)
    for slot, value in ((2, -1.0), (4, -1.5), (7, 5.0)):
        folded = x.copy()
        folded[slot] = value
        with pytest.raises(ArithmeticError, match="projection"):
            EdgePlane(folded)


def test_longitudinal_bond_with_offset_and_thermal_resultants():
    from tensyl.shells.element.energy import hessian
    from tensyl.shells.element.joint import EdgePlane

    # At unit radius and zero translation, axial and hoop displacement
    # derivatives map directly to the six local tangent increments.
    pick = np.eye(18)[:, [11, 10, 9, 5, 4, 3]]
    ref = np.array([1.0, 1, 0, 0, 0, 0])
    rng = np.random.default_rng(214)
    field = np.zeros(18)
    field[6:9] = [0.02, -0.03, 0.06]
    field[12:] = rng.normal(scale=0.04, size=6)
    thermal = np.array([0.1, 0.2, 0.0, 0.08, -0.09, 0.0])
    section = np.diag([6.0, 6.0, 2.0, 0.3, 0.3, 0.1])
    offset = np.eye(6)
    offset[:3, 3:] = 0.22 * np.eye(3)
    stock = offset.T @ section @ offset

    def response(x):
        plane = EdgePlane(x)
        f, K = np.zeros(12), np.zeros((12, 12))
        for j, C in enumerate((section, stock)):
            g, H = np.empty(18), np.empty((18, 18))
            hessian(field + pick @ plane.derivatives[j], ref, C, j * thermal, np.zeros(2), g, H)
            s = slice(6 * j, 6 * j + 6)
            f[s] = pick.T @ g
            K[s, s] = pick.T @ H @ pick
        r, tangent = plane.pull(f, K)
        return r, tangent, f, plane.jacobian.T @ K @ plane.jacobian

    x, a, b = rng.normal(scale=0.15, size=(3, 8))
    r, tangent, f, material = response(x)
    h = 1e-5
    direct = (EdgePlane(x + h * a).derivatives - EdgePlane(x - h * a).derivatives) / (2 * h)
    assert a @ r == pytest.approx(f @ direct.ravel(), rel=2e-9)
    change = (response(x + h * b)[0] - response(x - h * b)[0]) / (2 * h)
    np.testing.assert_allclose(tangent @ b, change, rtol=2e-8, atol=1e-10)
    assert a @ tangent @ b == pytest.approx(b @ tangent @ a, rel=1e-12)
    assert abs(a @ (material - tangent) @ b) > 1e-4
