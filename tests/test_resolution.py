"""Independent wavelength and scale checks on displaced reference shells."""

from dataclasses import replace

import numpy as np
import pytest

import tensyl as ts

pytest.importorskip("numba")
from tensyl.shells.results.resolution import mode_resolution

AL = ts.IsotropicMaterial(70e9, 0.3, density=2700, alpha=23e-6)
WALL = ts.Orthogrid(
    skin_thickness=0.002,
    total_height=0.017,
    material=AL,
    side="inward",
    stringers=ts.Ribs(width=0.003, pitch=0.13),
    rings=ts.Ribs(width=0.002, pitch=0.22),
)


def tube(section, n=64):
    part = ts.Shell(surface=ts.Cylinder(2.0, 4.0), section=section, elements=n)
    return ts.Assembly({"tube": part}).prepare(start=ts.Edge.clamped(), end=ts.Edge())


def test_prescribed_cylinder_waves_and_fourier_phase_weight():
    m = tube(ts.prepare(WALL))._mesh
    amplitudes = np.array([2.0, 1.0 - 1j, 3.0j])
    orders = (0, 4, 11)
    q = np.zeros((m.size, 3), dtype=complex)
    x = m.nodes[:, 0]
    # Two complete axial sine waves on length four. Cubic Hermite
    # interpolation reproduces the continuous RMS slope to < 1 ppm.
    q[2::6] = np.sin(np.pi * x)[:, None] * amplitudes
    q[3::6] = np.pi * np.cos(np.pi * x)[:, None] * amplitudes
    (a,) = mode_resolution(m, orders, q, ts.ValidityThresholds())
    assert a.part == "tube" and a.participation == pytest.approx(1.0)
    assert a.pitch == (0.22, 0.13)
    assert a.h_over_R == pytest.approx(0.017 / 2)
    assert a.p_over_R == pytest.approx((0, 0.13 / 2))
    # Integrate each sinusoid's square in theta. A constant counts twice.
    n_rms = np.sqrt((4**2 * 2 + 11**2 * 9) / (2 * 4 + 2 + 9))
    half = 2 * np.pi / n_rms
    assert a.half_wave == pytest.approx((1.0, half), rel=1e-6)
    assert a.elements_per_half_wave == pytest.approx(16, rel=1e-6)
    assert a.p_over_response == pytest.approx((0.22, 0.13 / half), rel=1e-6)
    assert set(a.findings) == {
        "hoop_pitch_over_radius",
        "meridian_pitch_over_half_wave",
        "hoop_pitch_over_half_wave",
    }
    (b,) = mode_resolution(
        m, orders, q * 1e-8, ts.ValidityThresholds(p_over_R=0.1, p_over_L_response=0.25)
    )
    assert not b.needs_review
    assert b.half_wave == pytest.approx(a.half_wave)


def test_coefficient_only_wall_keeps_unknowns_and_zero_motion_visible():
    raw = ts.ABDStiffness.from_tangent(ts.isotropic_plate(AL, 0.003).C8)
    m = tube(ts.prepare(raw))._mesh
    q = np.zeros((m.size, 1))
    with pytest.raises(ValueError, match="no displacement"):
        mode_resolution(m, [0], q, ts.ValidityThresholds())
    q[::6, 0] = m.nodes[:, 0]
    (report,) = mode_resolution(m, [0], q, ts.ValidityThresholds())
    assert report.p_over_response is None
    assert report.half_wave is not None and np.isinf(report.half_wave[1])
    assert set(report.findings) == {"pitch_unknown", "height_unknown"}
    drawing = tube(
        ts.prepare(raw, context=ts.ValidityContext(pitch=0.2, characteristic_height=0.01))
    )._mesh
    (known,) = mode_resolution(drawing, [0], q, ts.ValidityThresholds())
    assert known.pitch == (0.2, 0.2) and known.height == 0.01
    assert known.p_over_response is not None and known.p_over_response[1] == 0.0
    assert "peak_near_cut" in known.findings


def test_peak_at_grid_change_and_mode_localization():
    part = ts.Shell(surface=ts.Cylinder(2.0, 2.0), section=ts.prepare(WALL), elements=20)
    skin = ts.prepare(ts.Skin(thickness=0.003, material=AL))
    model = ts.Assembly({"forward": part, "aft": replace(part, section=skin)}).prepare(
        start=ts.Edge.clamped(), end=ts.Edge()
    )
    m = model._mesh
    q = np.zeros((m.size, 1))
    q[m.translations[len(m.nodes) // 2, 1], 0] = 1
    left, right = mode_resolution(m, [8], q, ts.ValidityThresholds())
    assert left.participation == pytest.approx(0.5)
    assert left.participation + right.participation == pytest.approx(1.0)
    assert left.peak_u is not None and left.peak_u > 0.95
    assert "peak_near_stiffness_change" in left.findings
    assert right.pitch_source == "continuous" and right.p_over_R is None
    assert right.height == 0.003
    q[:] = 0
    q[m.translations[4, 1], 0] = 1
    left, right = mode_resolution(m, [8], q, ts.ValidityThresholds())
    assert right.participation == 0 and right.half_wave is None
    assert right.findings == ("response_unresolved",)
