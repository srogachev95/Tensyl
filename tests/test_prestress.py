"""Frozen stress is virtual work on the reference, independently of the updated path."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("jax")

from tensyl.shells.analysis.prestress import _Pencil
from tensyl.shells.element import harmonics
from tensyl.shells.element.kinematics import measures
from tensyl.shells.system import action as tangent_action
from tensyl.shells.system.band import multiply

AL = ts.IsotropicMaterial(70e9, 0.0, alpha=23e-6)
SHEET = ts.prepare(ts.Skin(material=AL, thickness=0.01))
LOAD = ts.Case(name="compression", axial_force=-1e6, caps=True)


def tube(n=12):
    part = ts.Shell(surface=ts.Cylinder(2.0, 4.0), section=SHEET, elements=n)
    return ts.Assembly({"wall": part}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge(radial=True, circumferential=True, rotation=True)
    )


def test_initial_work_is_integral_of_axial_force_times_squared_slope():
    model = tube()
    linear = model.solve(LOAD, geometry="linear")
    pencil = _Pencil(linear, [0, 2, 4], None)
    rng = np.random.default_rng(985)
    v = rng.normal(size=pencil.shape[0])
    m = model._mesh
    q = pencil.metric.expand(v)
    # N11=F/(2 pi r) is the only initial resultant. The second
    # variation of Green strain 11 is the squared displacement slope.
    slope = np.einsum("eqij,ejk->eqik", m.shape[:, :, 1], q[m.indices])
    mean = np.sum((slope**2) @ np.array([1, 0.5, 0.5, 0.5, 0.5]), axis=-1)
    expected = -LOAD.axial_force / (4 * np.pi) * np.sum(mean * m.weights)
    assert v @ (pencil @ v) == pytest.approx(expected, rel=1e-11)
    with pytest.raises(ValueError, match="linear"):
        model.solve(LOAD).linear_buckling(orders=range(4))
    empty = model.solve(ts.Case(name="zero"), geometry="linear")
    with pytest.raises(ValueError, match="nonzero"):
        empty.linear_buckling(orders=range(3))


def test_compression_scales_and_the_dense_pencil_agrees():
    from scipy.linalg import eigh

    model = tube(n=6)
    state = model.solve(LOAD, geometry="linear")
    orders = [0, 2, 4]
    check = state.linear_buckling(orders=orders, tolerance=1e-8)
    assert check.factor is not None
    pencil = _Pencil(state, orders, None)
    dense = pencil @ np.eye(pencil.shape[0])
    np.testing.assert_allclose(dense, dense.T, atol=1e-14)
    expected = eigh(dense, eigvals_only=True)[-1]
    assert check.factor == pytest.approx(1 / expected, rel=1e-8)
    other = model.fourier(orders=orders).solve(replace(LOAD, axial_force=-2e6), geometry="linear")
    prediction = other.linear_buckling(orders=orders, tolerance=1e-8)
    assert prediction.factor == pytest.approx(0.5 * check.factor, rel=1e-8)
    assert prediction.dominant_order == check.dominant_order
    assert prediction.at([0, 1]).shape == (2, 7, 3)
    assert prediction.resolution()[0].participation == pytest.approx(1.0)
    assert check.equilibrium_residual < 1e-10


def test_initial_pressure_and_joint_stress_work_by_energy_difference():
    metal = replace(AL, nu=0.31)
    parts = {
        name: ts.Shell(
            surface=ts.Cylinder(1.5, 2.0),
            elements=6,
            section=ts.prepare(ts.Skin(material=metal, thickness=t)),
        )
        for name, t in (("a", 0.01), ("b", 0.018))
    }
    model = ts.Assembly(parts).prepare(start=ts.Edge.clamped(), end=ts.Edge())
    case = ts.Case(name="drawdown", caps=True, pressure=-25000, delta_temperature=2.0)
    linear = model.fourier(orders=range(3)).solve(
        case, loads=[ts.LateralForce(force=12000.0)], geometry="linear"
    )
    pencil = _Pencil(linear, range(3), 13)
    m = model._mesh
    v = np.random.default_rng(375).normal(size=pencil.shape[0])
    q = pencil.metric.expand(v)[m.indices]
    theta = 2 * np.pi * np.arange(13) / 13

    def field(local):
        values = np.einsum("eqijk,ekn->eqijn", m.shape, local)
        return harmonics.fields(values[:, :, None], harmonics.basis((0, 1, 2), theta), np)

    ref = m.reference[:, :, None]
    eta = measures(1.0e-24j * field(linear._local().reshape(q.shape)), ref)[0].imag / 1.0e-24
    forces = (
        np.einsum("eij,eqaj->eqai", m.abd, eta) - case.delta_temperature * m.thermal[:, None, None]
    )

    def work(step):
        raw = (step * q).reshape(len(q), -1)
        assert m.joints is not None
        corrected = m.joints.harmonic(raw, pencil.phi).local.reshape(q.shape)
        change, dv = measures(field(corrected), ref)
        energy = np.sum(forces * change, axis=-1) - case.pressure * dv
        return np.sum(m.weights * np.mean(energy, axis=-1))

    def difference(step):
        return (work(step) + work(-step)) / step**2

    expected = (4 * difference(0.025) - difference(0.05)) / 3
    assert -v @ (pencil @ v) == pytest.approx(expected, rel=1e-7)
    assert pencil.equilibrium_residual < 1e-9


def test_two_thickness_pencil_and_withheld_factor(monkeypatch):
    base = tube(n=6)
    land = ts.Land(
        section=ts.prepare(ts.Skin(material=replace(AL, nu=0.27), thickness=0.017, offset=-0.0035)),
        width=0.24,
        count=2,
    )
    model = base.with_regions({"wall": (land,)}).fourier(orders=[0, 2, 4])
    state = model.solve(LOAD, geometry="linear")
    pencil = _Pencil(state, model.orders, None)
    v = np.random.default_rng(981).normal(size=pencil.shape[0])
    physical = pencil.metric.expand(v).ravel()
    elastic = physical @ multiply(state._tangent, physical)
    assert v @ pencil.elastic(v) == pytest.approx(elastic, rel=1e-11)
    check = state.linear_buckling(orders=range(5))
    assert check.factor is not None and check.residual < 1e-5
    unresolved = state.linear_buckling(orders=range(7))
    assert unresolved.equilibrium_residual > 1e-5
    assert state.equilibrium_error(orders=range(7)) == pytest.approx(
        unresolved.equilibrium_residual
    )
    assert unresolved.factor is None and unresolved.status == "unresolved_equilibrium"
    monkeypatch.setattr(tangent_action, "_MAX_BYTES", 0)
    direct = _Pencil(state, model.orders, None)
    assert direct._action is None
    np.testing.assert_allclose(direct @ v, pencil @ v, atol=1e-11)
    np.testing.assert_allclose(direct.elastic(v), pencil.elastic(v), atol=1e-10)
