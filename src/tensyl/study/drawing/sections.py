"""Resolve one local construction for equilibrium, recovery and conduction."""

from __future__ import annotations

from functools import lru_cache

import numpy as np

import tensyl as ts
from tensyl.walls.state import von_mises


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


class Sections:
    def __init__(self, model):
        self.model = model
        self.study = model.study
        self.ref = self.study.reference_temperature
        self.build = lru_cache(maxsize=8192)(self._build)
        for wall in self.study.walls.values():
            if wall.kind == "laminate":
                if wall.material or wall.dimensions or not wall.layers:
                    raise ValueError("Supply a stack of plies for a laminate.")
                names = [p.material for p in wall.layers]
            else:
                if wall.layers or not wall.material:
                    raise ValueError("Use one metal on a physical skin or orthogrid.")
                names = [wall.material]
                expected = (
                    {"thickness"}
                    if wall.kind == "skin"
                    else {
                        "skin_thickness",
                        "total_height",
                        "stringer_width",
                        "ring_width",
                        "ring_pitch",
                    }
                )
                if wall.kind == "orthogrid" and not wall.stringer_count:
                    expected.add("stringer_pitch")
                if not expected <= wall.dimensions.keys() or wall.dimensions.keys() - expected - (
                    {"offset"} if wall.kind == "skin" else set()
                ):
                    raise ValueError(f"Expected wall dimensions {sorted(expected)}.")
            if any(n not in self.study.materials for n in names):
                raise ValueError("Unknown material.")
            if wall.stringer_count and wall.kind != "orthogrid":
                raise ValueError("Choose an orthogrid for a fixed stringer count.")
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
        d = {k: interpolate(v, u) for k, v in wall.dimensions.items()}
        if wall.stringer_count:
            d["stringer_pitch"] = 2 * np.pi * r / wall.stringer_count
        return d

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
        d = dict(dimensions)
        if wall.kind == "laminate":
            plies = [
                ts.Ply(self.material(p.material, t), p.thickness, p.angle) for p in wall.layers
            ]
            plate = ts.laminate_plate(plies)
            thermal = ts.laminate_thermal_resultants(plies) if t != self.ref else None
            section = ts.prepare(plate, thermal=thermal)
            a = [
                (
                    p.material.alpha
                    if isinstance(p.material, ts.IsotropicMaterial)
                    else p.material.alpha1
                    if p.material.alpha1 == p.material.alpha2
                    else None
                )
                for p in plies
            ]
            alpha = a[0] if all(x == a[0] for x in a) else None
            names = [p.material for p in wall.layers]
        else:
            m = self.material(wall.material, t)
            if not isinstance(m, ts.IsotropicMaterial):
                raise ValueError("Use a laminate for orthotropic plies.")
            names = [wall.material]
            alpha = m.alpha
            if wall.kind == "skin":
                section = ts.prepare(ts.Skin(material=m, **d))
            else:

                def ribs(k):
                    return ts.Ribs(pitch=d[k + "_pitch"], width=d[k + "_width"])

                section = ts.prepare(
                    ts.Orthogrid(
                        material=m,
                        skin_thickness=d["skin_thickness"],
                        total_height=d["total_height"],
                        stringers=ribs("stringer"),
                        rings=ribs("ring"),
                        side=wall.side,
                    )
                )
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
            key = (label, tuple(self.dimensions(label, u, r).items()), float(t))
            groups.setdefault(key, []).append(i)
        self.groups = []
        self.abd = np.empty((n, 6, 6))
        self.offset = np.zeros((n, 6))
        self.shift = np.zeros((n, 6))
        self.density = np.empty(n)
        self.unverified = set()
        self.findings = set()
        thresholds = ts.ValidityThresholds()
        for key, indices in groups.items():
            label, d, t = key
            ids = np.asarray(indices)
            sec, alpha, names = self.build(*key)
            self.groups.append((ids, sec, names, t))
            self.abd[ids] = sec.abd
            self.density[ids] = sec.areal_mass if sec.areal_mass is not None else np.nan
            dims = dict(d)
            r, tx, _, km = m.reference[ids].T
            curvature = np.maximum(abs(km), abs(tx / r))
            wall = self.study.walls[label]
            height = dims.get(
                "total_height", dims.get("thickness", sum(v.thickness for v in wall.layers))
            )
            if np.max(curvature) * height > thresholds.h_over_R:
                self.findings.add(f"{label}.height_over_radius")
            if wall.kind == "orthogrid":
                pitch = max(dims["ring_pitch"], dims["stringer_pitch"])
                if pitch * np.max(curvature) > thresholds.p_over_R:
                    self.findings.add(f"{label}.pitch_over_radius")
                if any(self.study.parts[k].openings for k in set(m.owners[ids])):
                    self.findings.add(f"{label}.rib_terminations_unresolved")
                self.findings.add(f"{label}.check_response_wavelength")
            if t == self.ref:
                continue
            self.offset[ids] = sec.thermal.equivalent_load(1.0)[:6]
            if alpha is not None:
                # Recovery already subtracts the integrated extension. Subtract
                # only the difference between that and the natural metric.
                self.shift[ids, :2] = 0.5 * alpha**2
                self.shift[ids, 3] = -alpha * km
                self.shift[ids, 4] = alpha * tx / r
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

        if wall.kind == "laminate":
            result = np.zeros((2, 2))
            for p in wall.layers:
                c, s = np.cos(p.angle), np.sin(p.angle)
                R = np.array([[c, -s], [s, c]])
                result += p.thickness * (R * k(p.material)) @ R.T
            return result
        thickness = d.get("thickness", d.get("skin_thickness"))
        h = np.full(2, thickness, dtype=float)
        if wall.kind == "orthogrid":
            h += (d["total_height"] - thickness) * np.array(
                [d["stringer_width"] / d["stringer_pitch"], d["ring_width"] / d["ring_pitch"]]
            )
        return np.diag(h * k(wall.material))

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
            stress = state.ply_stress(axes="material")
            for j, name in enumerate(names):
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
            if isinstance(sec.wall, ts.Orthogrid):
                ribs = state.recover()
                for fiber in ("inward", "outward"):
                    for j, member in enumerate(ribs.labels):
                        value = ribs.axial_stress(fiber=fiber, member=j)
                        for mode, v in (("rib_compression", -value), ("rib_tension", value)):
                            check(ids, names[0], t, mode, np.maximum(v, 0), member + " " + fiber)
        return dict(
            peak=peak,
            governing=governing,
            missing=sorted(missing),
            unverified_curvature=sorted(self.unverified),
            findings=sorted(self.findings),
            coverage="partial" if missing or self.unverified else "sampled",
        ), utilization
