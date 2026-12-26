"""Reproduce the wall answers recorded before replacing the cell and plate APIs."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

import tensyl as ts

REFERENCE = json.loads((Path(__file__).parent / "data/wall_reference.json").read_text())
CASES = REFERENCE["cases"]
LOAD = REFERENCE["load"]
MATERIALS = {
    name: (ts.OrthotropicPlyMaterial if "E1" in data else ts.IsotropicMaterial)(**data)
    for name, data in REFERENCE["materials"].items()
}


def _assert_close(actual, expected, scale=None):
    expected = np.asarray(expected)
    if scale is None:
        scale = np.max(abs(expected))
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-13 * scale, strict=True)


def _check_properties(abd, mass, thermal, expected):
    # Use sqrt(A D) for coupling so a symmetric stack may cancel to roundoff.
    ref = np.array(expected["abd"])
    a, d = abs(ref[:3, :3]).max(), abs(ref[3:, 3:]).max()
    _assert_close(abd[:3, :3], ref[:3, :3])
    _assert_close(abd[:3, 3:], ref[:3, 3:], sqrt(a * d))
    _assert_close(abd[3:, :3], ref[3:, :3], sqrt(a * d))
    _assert_close(abd[3:, 3:], ref[3:, 3:])
    _assert_close(mass, expected["areal_mass"])
    if expected["thermal"] is None:
        assert thermal is None
    else:
        loads = np.array(expected["thermal"])
        _assert_close(thermal[:3], loads[:3])
        moment_scale = abs(loads[3:]).max() or abs(loads[:3]).max() * sqrt(d / a)
        _assert_close(thermal[3:], loads[3:], moment_scale)
