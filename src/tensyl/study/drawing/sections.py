"""Resolve one local construction for equilibrium, recovery and conduction."""

from __future__ import annotations

from functools import lru_cache

import numpy as np

import tensyl as ts
from tensyl.io._wall import Ply, SectionInput, Spacer, Web
from tensyl.wall import von_mises


def interpolate(table, x):
    if isinstance(table, (int, float)):
        return float(table)
    xs, ys = np.asarray(table).T
    if np.any(np.diff(xs) <= 0) or np.any(x < xs[0] - 1e-10) or np.any(x > xs[-1] + 1e-10):
        raise ValueError(f"Outside or unordered table [{xs[0]}, {xs[-1]}].")
    return np.interp(x, xs, ys)


def expansion(table, t0, t, kind):
    """Return total free engineering extension relative to the original drawing."""
    if kind == "total":
        return interpolate(table, t) - interpolate(table, t0)
    if np.isscalar(table):
        return table * (t - t0)
    x = np.asarray(table)[:, 0]
    nodes = np.r_[min(t, t0), x[(x > min(t, t0)) & (x < max(t, t0))], max(t, t0)]
    return np.sign(t - t0) * np.trapezoid(interpolate(table, nodes), nodes)


def natural_shift(alpha, meridian, hoop):
    """Additional metric and curvature strains under common free expansion."""
    meridian, hoop = np.broadcast_arrays(meridian, hoop)
    shift = np.zeros(meridian.shape + (6,))
    shift[..., :2] = 0.5 * alpha**2
    shift[..., 3] = -alpha * meridian
    shift[..., 4] = alpha * hoop
    return shift


class Sections:
    def __init__(self, model):
        self.model = model
        self.study = model.study
        self.ref = self.study.reference_temperature
        self.build = lru_cache(maxsize=8192)(self._build)
        for wall in self.study.walls.values():
            if isinstance(wall, SectionInput):
                continue
            for layer in wall.layers:
                if not isinstance(layer, Spacer) and layer.material not in self.study.materials:
                    raise ValueError(f"Unknown material {layer.material}.")
        for mat in self.study.materials.values():
            limits = (
                {"yield", "rib_tension", "rib_compression"}
                if mat.kind == "metal"
                else {"Xt", "Xc", "Yt", "Yc", "S"}
            )
            if not mat.limits.keys() <= limits:
                raise ValueError("Unknown strength limit.")
            for table in mat.limits.values():
                if np.any((np.asarray(table)[:, 1] if isinstance(table, list) else table) <= 0):
                    raise ValueError("Allowables must be positive magnitudes.")

    def dimensions(self, name, u, r):
        wall = self.study.walls[name]
        if isinstance(wall, SectionInput):
            return ()
        return tuple(interpolate(v, u) for v in wall.dimensions(r))

    def material(self, name, t):
        m = self.study.materials[name]
        values = {}
        for key, table in m.properties.items():
            if key in ("alpha", "alpha1", "alpha2"):
                values[key] = expansion(table, self.ref, t, m.expansion)
            else:
                values[key] = interpolate(table, t)
        cls = ts.IsotropicMaterial if m.kind == "metal" else ts.OrthotropicPlyMaterial
        return cls(**values)

    def _build(self, name, dimensions, t):
        wall = self.study.walls[name]
        if isinstance(wall, SectionInput):
            section = wall.build()
            if t != self.ref:
                if section.thermal is None:
                    raise ValueError("Every heated constituent needs thermal expansion.")
                section = ts.Section(
                    section.abd,
                    shear=section.shear,
                    areal_mass=section.areal_mass,
                    thermal=section.thermal * (t - self.ref),
                    pitch=section.pitch,
                    height=section.height,
                )
            return section, None, ([], [])
        names = [k.material for k in wall.layers if not isinstance(k, Spacer)]
        materials = {key: self.material(key, t) for key in set(names)}
        section = wall.build(materials, dimensions)
        extension = [
            m.alpha
            if isinstance(m, ts.IsotropicMaterial)
            else m.alpha1
            if m.alpha1 == m.alpha2
            else None
            for m in materials.values()
        ]
        alpha = extension[0] if extension and len(set(extension)) == 1 else None
        sheets = [k.material for k in wall.layers if isinstance(k, Ply)]
        ribs = [(k.material, r.name) for k in wall.layers if isinstance(k, Web) for r in k.ribs]
        names = (sheets, ribs)
        if t != self.ref and section.thermal is None:
            raise ValueError("Every heated constituent needs thermal expansion.")
        if alpha is not None and alpha <= -1:
            raise ValueError("Nonpositive thermal stretch.")
        return section, alpha, names

    def prepare(self, temperature):
        m = self.model
        n = len(m.u)
        groups = {}
        for i, (label, u, r, t) in enumerate(
            zip(m.wall, m.u, m.reference[:, 0], temperature, strict=True)
        ):
            key = (label, self.dimensions(label, u, r), float(t))
            groups.setdefault(key, []).append(i)
        self.groups = []
        self.abd = np.empty((n, 6, 6))
        self.offset = np.zeros((n, 6))
        self.shift = np.zeros((n, 6))
        self.density = np.empty(n)
        self.unverified = set()
        self.findings = set()
        thresholds = ts.SpacingLimits()
        for key, indices in groups.items():
            label, d, t = key
            ids = np.asarray(indices)
            sec, alpha, names = self.build(*key)
            self.groups.append((ids, sec, names, t))
            self.abd[ids] = sec.abd
            self.density[ids] = sec.areal_mass if sec.areal_mass is not None else np.nan

            r, tx, _, km = m.reference[ids].T
            curvature = np.maximum(abs(km), abs(tx / r))
            if sec.height is not None and np.max(curvature) * sec.height > thresholds.h_over_R:
                self.findings.add(f"{label}.height_over_radius")
            if sec.pitch is not None:
                pitch = max(sec.pitch)
                if pitch * np.max(curvature) > thresholds.p_over_R:
                    self.findings.add(f"{label}.pitch_over_radius")
                self.findings.add(f"{label}.check_response_wavelength")
            if t == self.ref:
                continue
            self.offset[ids] = sec.thermal
            if alpha is not None:
                # Recovery already subtracts the integrated extension. Subtract
                # only the difference between that and the natural metric.
                self.shift[ids] = natural_shift(alpha, km, tx / r)
                self.offset[ids] += self.shift[ids] @ sec.abd.T
            elif np.any(abs(km) + abs(tx / r) > 1e-12):
                self.unverified.add(label)
        self.mass = None if np.isnan(self.density).any() else float(self.density @ m.weight)
        return self

    def conductance(self, name, u, r, t):
        wall = self.study.walls[name]
        d = self.dimensions(name, u, r)

        def k(mat):
            a = self.study.materials[mat]
            if a.conductivity is None:
                raise ValueError(f"Missing conductivity for {mat}.")
            k1 = interpolate(a.conductivity, t)
            k2 = (
                k1
                if a.transverse_conductivity is None
                else interpolate(a.transverse_conductivity, t)
            )
            if min(k1, k2) <= 0:
                raise ValueError("Use positive conductivity.")
            return np.array([k1, k2])

        if isinstance(wall, SectionInput):
            raise ValueError("Conduction needs a wall drawing.")
        sec, _, _ = self.build(name, d, t)
        result = np.zeros((2, 2))
        for strip in sec.strips:
            if isinstance(strip.part, ts.Core):
                continue
            c, s = np.cos(strip.part.angle), np.sin(strip.part.angle)
            R = np.array([[c, -s], [s, c]])
            conductivity = k(wall.layers[strip.layer].material)
            if isinstance(strip.part, ts.Rib):
                conductivity[1] = 0.0
            result += strip.moments[0] * (R * conductivity) @ R.T
        return result

    def recover(self, strains):
        model = self.model
        peak = None
        governing = None
        missing = set()
        utilization = np.full(len(strains), np.nan)

        def check(ids, material, t, mode, value, location):
            nonlocal peak, governing
            mat = self.study.materials[material]
            limit = mat.limits.get(mode)
            if limit is None and mode.startswith("rib"):
                limit = mat.limits.get("yield")

            def record(i):
                j = int(ids[i])
                return dict(
                    part=str(model.owners[j]),
                    wall=model.wall[j],
                    u=float(model.u[j]),
                    theta=float(model.angle[j]),
                    temperature=t,
                    material=material,
                    mode=mode,
                    location=location,
                    stress=float(value[i]),
                )

            i = int(np.argmax(value))
            if peak is None or value[i] > peak["stress"]:
                peak = record(i)
            if limit is None or isinstance(limit, list) and not limit[0][0] <= t <= limit[-1][0]:
                missing.add(f"{material}.{mode}")
                return
            allowed = interpolate(limit, t)
            ratio = value / allowed
            utilization[ids] = np.fmax(utilization[ids], ratio)
            if governing is None or ratio[i] > governing["ratio"]:
                governing = dict(**record(i), allowable=float(allowed), ratio=float(ratio[i]))

        for ids, sec, names, t in self.groups:
            eta = strains[ids] - self.shift[ids]
            state = sec.evaluate(
                strain=eta[:, :3], curvature=eta[:, 3:], delta_temperature=float(t != self.ref)
            )
            sheets, ribs = names
            if not sheets and not ribs:
                missing.add("stress_unavailable")
                continue
            stress = state.sheet_stress(axes="material") if sheets else None
            for j, name in enumerate(sheets):
                assert stress is not None
                for face, label in enumerate(("inward", "outward")):
                    place = f"layer {j} {label}"
                    sigma = stress[:, j, face]
                    if self.study.materials[name].kind == "metal":
                        check(ids, name, t, "yield", von_mises(sigma), place)
                    else:
                        x, y, s = sigma.T
                        for mode, v in (
                            ("Xt", x),
                            ("Xc", -x),
                            ("Yt", y),
                            ("Yc", -y),
                            ("S", abs(s)),
                        ):
                            check(ids, name, t, mode, np.maximum(v, 0.0), place)
            if ribs:
                stresses = state.rib_stress()
                for f, fiber in enumerate(("inward", "outward")):
                    for j, (material, member) in enumerate(ribs):
                        value = stresses[:, j, f]
                        modes = (
                            ("rib_compression", "rib_tension")
                            if self.study.materials[material].kind == "metal"
                            else ("Xc", "Xt")
                        )
                        for mode, v in zip(modes, (-value, value), strict=True):
                            check(ids, material, t, mode, np.maximum(v, 0), member + " " + fiber)
        return dict(
            peak=peak,
            governing=governing,
            missing=sorted(missing),
            unverified_curvature=sorted(self.unverified),
            findings=sorted(self.findings),
            coverage="partial" if missing or self.unverified else "sampled",
        ), utilization
