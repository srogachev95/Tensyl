"""Standalone CalculiX 2.23 comparison for the stage fixtures. No Tensyl imports.

Run with a new output directory. Geometry and loads use SI. See the
CalculiX 2.23 manual sections 6.2.14 and 7.5 for S8R and *BUCKLE.
"""

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
from pathlib import Path

import numpy as np


def deck(case, n, m, *, graded=False):
    nodes = {}
    coords = {}
    quads = []
    fans = []
    sets = {}
    lines = []
    interrupted = case in ("gaps", "eccentric", "gapped_buckling")
    if graded and not interrupted:
        raise ValueError("Grading here is for the two-cylinder test.")

    def angle(i):
        if not graded:
            return i * math.pi / n
        if i % 2:
            return (angle(i - 1) + angle(i + 1)) / 2
        pitch = n // 4
        quadrant, j = divmod(i // 2, pitch)
        j = min(j, pitch - j)
        inner = pitch // 8
        if j <= inner:
            degrees = 5 * (1 - (1 - j / inner) ** 1.6)
        else:
            degrees = 5 + 40 * ((j - inner) / (pitch / 2 - inner)) ** 1.6
        if (i // 2) % pitch > pitch // 2:
            degrees = 90 - degrees
        return math.radians(90 * quadrant + degrees)

    def node(x, r, i, side=""):
        i = i % (2 * n) if r else 0
        # Keep coincident nodes distinct strictly inside each 10 degree gap.
        # The endpoints belong to the weld on both sides of the joint.
        separate = (
            x == 1
            and abs((angle(i) + math.pi / 4) % (math.pi / 2) - math.pi / 4)
            < math.radians(5) - 1e-13
        )
        key = (round(x, 12), round(r, 12), i, side if separate else "")
        if key not in nodes:
            j = len(nodes) + 1
            nodes[key] = j
            a = angle(i)
            coords[j] = (x, r * math.cos(a), r * math.sin(a))
        return nodes[key]

    def span(curve, count, side=""):
        def k(i, j):
            return node(*curve(j / (2 * count)), i, side)

        for j in range(0, 2 * count, 2):
            for i in range(0, 2 * n, 2):
                if k(i, j) == k(i + 2, j):
                    fans.append(
                        [
                            k(i, j),
                            k(i + 2, j + 2),
                            k(i, j + 2),
                            k(i + 2, j + 1),
                            k(i + 1, j + 2),
                            k(i, j + 1),
                        ]
                    )
                else:
                    quads.append(
                        [
                            k(i, j),
                            k(i + 2, j),
                            k(i + 2, j + 2),
                            k(i, j + 2),
                            k(i + 1, j),
                            k(i + 2, j + 1),
                            k(i + 1, j + 2),
                            k(i, j + 1),
                        ]
                    )
        return [[k(i, j) for i in range(2 * n)] for j in (0, count, 2 * count)]

    if interrupted:
        if n % 72:
            raise ValueError("Put element boundaries at every weld end (multiple of 72).")

        def station(t):
            if not graded:
                return t
            i = round(t * 2 * m)
            return ((i // 2 / m) ** 1.6 + ((i + 1) // 2 / m) ** 1.6) / 2

        base, _, lower = span(lambda t: (1 - station(1 - t), 1.0), m, "lower")
        upper, middle, top = span(lambda t: (1 + station(t), 1.0), m, "upper")
        sets.update(LOWER=lower, UPPER=upper, TOP=top)
    elif case == "cap":
        _, middle, base = span(lambda t: (1 - math.cos(0.4 * t), math.sin(0.4 * t)), m)
        sets["TIP"] = [node(0, 0, 0)]
    else:
        base, middle, top = span(lambda t: (2 * t, 1.0), m)
        sets["TOP"] = top
        if case == "junction":
            _, _, branch = span(lambda t: (1 + 0.7 * t, 1 - 0.3 * t), m // 2)
            sets["BRANCH"] = branch
    sets.update(BASE=base, MID=middle)
    lines = ["*NODE", *(f"{k}, {x:.12g}, {y:.12g}, {z:.12g}" for k, (x, y, z) in coords.items())]
    e = 0
    for group, kind in ((quads, "S8R"), (fans, "S6")):
        if group:
            lines.append(f"*ELEMENT, TYPE={kind}, ELSET=WALL")
            for row in group:
                e += 1
                lines.append(", ".join(map(str, [e, *row])))
    for label, ids in sets.items():
        lines.append(f"*NSET, NSET={label}")
        lines.extend(str(j) for j in ids)
    lines += [
        "*MATERIAL, NAME=AL",
        "*ELASTIC",
        "70000000000., 0.3",
        "*SHELL SECTION, ELSET=WALL, MATERIAL=AL",
        "0.01",
        "*BOUNDARY",
        "BASE, 1, 6",
    ]
    if case == "buckling":
        lines += ["TOP, 2, 3"]
    lines += ["*STEP"]
    if case in ("buckling", "gapped_buckling"):
        lines += ["*BUCKLE", "5, 0.001, 28, 150"]
    else:
        lines += ["*STATIC"]
    if case in ("pressure", "cap"):
        # Positive P follows the outward shell normal for this node order.
        lines += ["*DLOAD", "WALL, P, 100000."]
    if case != "cap":
        lines += ["*CLOAD"]

        def axial(ids, force):
            for i, j in enumerate(ids):
                scale = 1 + 0.8 * math.cos(angle(i)) if case == "eccentric" else 1
                if graded:
                    scale *= (angle(i + 1) - angle(i - 1)) * n / (2 * math.pi)
                lines.append(f"{j}, 1, {scale * force * (1 + i % 2) / (3 * n):.12g}")

        forces = {
            "buckling": -1e7,
            "gapped_buckling": -1e7,
            "junction": -200000.0,
            "pressure": 1e5 * math.pi,
        }
        axial(top, forces.get(case, 1000.0))
        if case == "junction":
            axial(branch, -100000.0)
    for name in sets:
        lines.extend([f"*NODE PRINT, NSET={name}, TOTALS=YES", "U, RF"])
    lines += ["*NODE FILE, OUTPUT=2D", "U", "*END STEP"]
    return "\n".join(lines) + "\n", coords, sets


def read(path, coords, sets):
    text = path.read_text()
    out = {}
    factors = re.findall(r"(?m)^\s+\d+\s+([+-]?\d\.\d+E[+-]\d+)\s*$", text)
    if factors:
        out["multipliers"] = list(map(float, factors[:5]))
    for name, ids in sets.items():
        matches = re.findall(
            r"displacements [^\n]*for set " + name + r" .*?\n\s*\n(.*?)(?:\n\s*\n|$)",
            text,
            re.S | re.I,
        )
        if not matches:
            continue
        disp = {}
        for line in matches[1 if factors else 0].strip().splitlines():
            a = line.split()
            if len(a) == 4:
                disp[int(a[0])] = np.array([float(x) for x in a[1:]])
        if not disp:
            continue
        u = np.array([disp[j] for j in ids])
        x = np.array([coords[j] for j in ids])
        radial = np.sum(u[:, 1:] * x[:, 1:], axis=1) / np.maximum(
            np.linalg.norm(x[:, 1:], axis=1), 1e-30
        )
        out[name] = dict(axial=float(u[:, 0].mean()), radial=float(radial.mean()))
        if name in ("LOWER", "UPPER") and not factors:
            out[name]["gap_center"] = u[:: len(u) // 4, 0].tolist()
        if factors:
            phase = np.unwrap(np.arctan2(x[:, 2], x[:, 1]))
            # Retain phase order even when the reference mesh is graded.
            if np.ptp(phase) > 0:
                samples = np.interp(
                    np.arange(len(ids)) * 2 * np.pi / len(ids), phase, radial, period=2 * np.pi
                )
                out[name]["order"] = int(np.argmax(abs(np.fft.rfft(samples))))
    if not factors and "LOWER" in out and "UPPER" in out:
        out["jump"] = (np.array(out["UPPER"]["gap_center"]) - out["LOWER"]["gap_center"]).tolist()
    support = re.search(r"total force [^\n]*for set BASE [^\n]*\n\s+([-+0-9.E]+)", text)
    if support:
        out["reaction"] = float(support.group(1))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    p.add_argument("--ccx", type=Path, default=Path("validation/.solver-env/bin/ccx"))
    p.add_argument("--hoop", type=int, default=32)
    p.add_argument("--spans", type=int, default=16)
    p.add_argument("--gaps", action="store_true")
    p.add_argument("--graded", action="store_true")
    p.add_argument("--gap-buckling", action="store_true")
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    results = {}
    cases = ("gaps", "eccentric") if args.gaps else ("pressure", "cap", "junction", "buckling")
    if args.gap_buckling:
        cases = ("gapped_buckling",)
    for case in cases:
        content, coords, sets = deck(case, args.hoop, args.spans, graded=args.graded)
        (args.output / (case + ".inp")).write_text(content)
        run = subprocess.run(
            [str(args.ccx.resolve()), case],
            cwd=args.output,
            env={**os.environ, "OMP_NUM_THREADS": "1"},
            capture_output=True,
            text=True,
            check=False,
        )
        (args.output / (case + ".log")).write_text(run.stdout + run.stderr)
        record = dict(
            sha256=hashlib.sha256(content.encode()).hexdigest(),
            exit=run.returncode,
            n=args.hoop,
            m=args.spans,
            graded=args.graded,
        )
        if not run.returncode:
            record.update(read(args.output / (case + ".dat"), coords, sets))
        results[case] = record
        print(case, record, flush=True)
    (args.output / "results.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
