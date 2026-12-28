"""Reopen the adaptive results without rerunning the buckling searches."""

import json
from pathlib import Path
from statistics import median
from sys import argv

import numpy as np

from tensyl import inspection

from . import cases, controls, field


def read(root, key):
    return json.loads((root / f"{key}.json").read_text())


def load(name, factor):
    if name == "tube":
        return f"−{factor * 100:.5f} kPa"
    return f"−{factor * 1000:,.2f} kip" if name == "barrel" else f"−{factor:.5f} MPa"


def mode_view(name, kind, label, row, motion, total):
    """Save the measured nodal motion as a low-rank array for the existing inspector."""
    if name == "tube":
        base, case = cases.downcomer(row["elements"], length=row["length_in"])
    else:
        base, case = getattr(cases, name)(row["elements"])
    (shell,) = base.assembly.parts.values()
    points = base.assembly.at(name, u=shell.stations)
    values = motion.reshape(len(motion), -1)
    left, scale, right = np.linalg.svd(values, full_matrices=False)
    rank = int(np.sum(scale > 1.0e-13 * scale[0]))
    basis = left[:, :rank]
    coeff = right[:rank].T * scale[:rank]
    np.testing.assert_allclose(basis @ coeff.T, values, atol=1e-10)
    part = dict(
        name=name,
        u=shell.stations,
        x=points.x,
        r=points.radius,
        normal=points.normal,
        coefficients=inspection._pack(coeff),
        missing=[],
    )
    event = {"linear": "Linear", "turn": "Limit point", "bifurcation": "Bifurcation"}[row["event"]]
    title = f"{name.title()} · {label} · {'linear' if kind == 'linear' else 'path'}"
    edges = []
    detail = f"{total:.2f} s with refinement"
    trial = list(range(row["order"] + 1))
    basis_label = f"{row.get('width', 0)} angular coordinates per sector"
    if shell.regions:
        (land,) = shell.regions
        edge = round(64 * float(land.aperture(base._mesh.reference[0, 0, 0])) / land.period)
        edges = [64 * j + b for j in range(land.count) for b in (0, edge)]
    else:
        title = f"{row['length_in']} in tube · {label}"
        detail = f"{row['lobes']} lobes · {row['elements']} elements"
        if row["method"] == "hp":
            trial = [0]
            basis_label = f"Degree {row['order']} · eight sectors"
        else:
            basis_label = f"Fourier orders zero through {row['order']}"
    # Each mode in this report covers exactly one part. The sampled
    # translations locate the largest displayed nodal displacement.
    # They do not carry the slope data needed for a wavelength estimate.
    peak = np.argmax(np.linalg.norm(motion, axis=-1).max(axis=0))
    findings = ["grid_pitch_relative_to_mode"] if name == "barrel" else []
    view = dict(
        name=title,
        kind="mode",
        parts=[part],
        case=case,
        phaseIndex=row["phase"],
        angles=len(motion),
        repeats=1,
        fields={},
        trial=trial,
        discretization=f"{row['elements']} meridian elements · {basis_label}",
        resolution=[
            dict(
                part=name,
                participation=1.0,
                peak_u=shell.stations[peak],
                pitch=shell.wall.pitch,
                findings=findings,
            )
        ],
        factor=row["factor"],
        residual=row["residual"],
        columns=rank,
        basis=inspection._pack(basis),
        method="frozen" if kind == "linear" else "path",
        lower=row.get("before"),
        upper=row.get("after"),
        search="predicted" if kind == "linear" else "bracketed",
        landEdges=edges,
        initialField="normal",
        amplification=23,
        yaw=1.17 if name == "dome" else 0.54,
        caption=f"{title} · {load(name, row['factor'])}",
        subtitle=f"{event} · {detail} · arbitrary mode scale",
    )
    for key in ("normal", "radial", "axial", "circumferential", "magnitude"):
        inspection._field(view, key.capitalize(), "Relative motion", key, "relative")
    return view


def table(headers, rows):
    titles = "".join(f"<th>{name}</th>" for name in headers.split("|"))
    cells = "".join("<tr>" + "".join(f"<td>{cell}</td>" for cell in row) + "</tr>" for row in rows)
    return (
        f'<div class="scroll"><table><thead><tr>{titles}</tr></thead>'
        f"<tbody>{cells}</tbody></table></div>"
    )


def timings(root, views):
    summary, history = [], []
    for kind in ("path", "linear"):
        for name in ("barrel", "dome"):
            result = controls.compare(root, name, kind)
            heading = f"{name.title()} · {kind}"
            reference = None
            for method, label in (("hp", "hp"), ("enriched", "Fourier + local")):
                key = f"{name}-{kind}-{method}"
                records = read(root, key)
                total = records[-1]["total"]
                final = records[-1]["result"]
                motion = np.load(root / f"{key}.npy")
                if reference is None:
                    reference = motion
                elif np.sum(motion * reference) < 0:
                    motion = -motion
                views.append(mode_view(name, kind, label, final, motion, total))
                for i, row in enumerate((r for r in records if "elements" in r), 1):
                    history.append(
                        [
                            heading,
                            label,
                            i,
                            row["elements"],
                            row["width"],
                            row["order"],
                            row["step"] or "—",
                            row["phase"],
                            load(name, row["factor"]),
                            f"{row['seconds']:.2f}",
                        ]
                    )
            summary.append(
                [
                    heading,
                    load(name, result["hp"]),
                    load(name, result["enriched"]),
                    f"{result['load_change']:.6%}",
                    f"{result['overlap']:.7f}",
                    f"{result['hp_seconds']:.2f}",
                    f"{result['enriched_seconds']:.2f}",
                    f"{result['speedup']:.2f}×",
                ]
            )
    return table(
        "Drawing|hp|Fourier + local|Load gap|Overlap|hp, s|Fourier, s|Time ratio", summary
    ), table("Drawing|Basis|Trial|Elements|Columns|Max n|Step|Phase|Result|Time, s", history)


def smooth_views(root, views):
    rows = []
    for name in ("smooth", "short"):
        data = read(root, name)
        length = data[-1]["length_in"]
        for method, label in (("hp", "hp"), ("fourier", "Fourier")):
            final = next(row for row in reversed(data) if row["method"] == method)
            motion = np.load(root / f"tube-{length}-{method}.npy")
            views.append(mode_view("tube", "linear", label, final, motion, 0))
        for row in data:
            if row["elements"] == final["elements"]:
                rows.append(
                    [
                        length,
                        row["method"],
                        row["order"],
                        row["lobes"],
                        row["phase"],
                        f"{row['pressure_Pa'] / 1000:.6f}",
                        f"{row['seconds']:.3f}",
                    ]
                )
    return table("Length, in|Basis|Degree or max n|Lobes|Phase|Pressure, kPa|Time, s", rows)


def report(root):
    views = []
    summary, history = timings(root, views)
    smooth = smooth_views(root, views)
    tube = read(root, "tube-path")[-1]
    runs = read(root, "stage")
    rows = []
    for method, label in (
        ("hp", "hp · constant"),
        ("enriched", "Fourier · constant"),
        ("explicit", "hp · six columns"),
    ):
        run = runs[method][0]
        head = next(
            r for r in run["extremes"] if r["part"] == "dome" and r["quantity"] == "von_mises"
        )
        last = run["history"][-1]
        elapsed = median(d["total"] for d in runs[method])
        rows.append(
            [
                label,
                len(run["history"]),
                last["elements"],
                f"{head['value'] / 1e6:.4f}",
                f"{last['common_pressure_Pa'] / 1e3:.4f}",
                f"{last['reaction_N'] / 1e3:.3f}",
                f"{elapsed:.3f}",
            ]
        )
    stage = table("Stage|Meshes|Elements|Common head, MPa|Δp, kPa|Support, kN|Time, s", rows)
    base, case = cases.stage(runs["hp"][0]["history"][-1]["elements"] // 60)
    (ascent,) = inspection._views(
        "Stage · ascent", field.equilibrium(base, case), samples=7, angles=1
    )
    ascent.update(caption="Common-dome stage · ascent", cutaway=True)
    views.append(ascent)
    path = inspection._save(root / "results.html", "Adaptive shell comparison", "SI", views, None)
    html = path.read_text()
    extra = f"""<section id="timings">
    <a href="#workspace">Explore 3D results ↓</a>
    <details open><summary>First loss and linear prediction</summary>{summary}
    <p>Times include all meshes, rejected steps and shape checks. The ratio divides
    enriched Fourier time by hp time. Overlap is squared displacement correlation
    across both final meshes, allowing a rotated phase partner. A value of one
    means the sampled shapes agree up to sign, amplitude and phase.</p>
    <p>Compression and external pressure are negative. Only the linear barrel
    allows independent in-plane slopes at the weld. Both nonlinear paths keep
    common slopes. Check local ribs and skin bays separately. The pitch is
    appreciable relative to the barrel half waves.</p></details>
    <details><summary>Every refinement trial</summary>{history}
    <p>Columns count angular coordinates per sector. Max n is the highest
    included Fourier harmonic. Zero means that all variation within the
    sector comes from polynomials. Each series ends with its accepted solve.</p></details>
    <details><summary>Common-dome strength and support balance</summary>{stage}
    <p>Each cost includes stress recovery and the final sampling check. Both
    constant fields use the same equilibrium equations. The six-column solve
    checks this simplification independently.</p></details>
    <details><summary>Smooth tubes under external pressure</summary>{smooth}
    <p>These are individual linear calculations at 144 elements. Both tubes have
    12 in mean diameter, 0.060 in wall thickness and clamped ends. The phase
    labels refer to eight sectors. A seven-lobe wave belongs to phase one.
    The orientation on a smooth tube is arbitrary.</p>
    <p>On the 100 in tube at 96 elements, the nonlinear path gave
    {tube["hp"]["pressure_Pa"] / 1000:.5f} kPa in {tube["hp"]["seconds"]:.3f} s with hp and
    {tube["fourier"]["pressure_Pa"] / 1000:.5f} kPa in {tube["fourier"]["seconds"]:.3f} s
    with Fourier. These times cover one path each.</p></details></section>"""
    style = """<style>
    #timings {margin-bottom:16px}
    #timings a {display:inline-block;color:var(--accent);margin-bottom:10px;font-weight:600}
    #workspace {scroll-margin-top:10px}
    #timings details {padding:10px 15px;margin-bottom:6px}
    #timings p {margin:6px 0;color:var(--quiet);font-size:13px;max-width:116ch}
    #timings td,#timings th {padding:6px 10px;white-space:nowrap}
    #timings td:last-child {font-weight:600;color:var(--accent)}
    #timings tr:hover {background:var(--surface)}
    #cases {display:grid;grid-template-columns:repeat(4,minmax(0,1fr));width:100%}
    #cases button:last-child {grid-column:1/-1}
    @media(max-width:980px){#cases {grid-template-columns:repeat(2,minmax(0,1fr))}}
    </style>"""
    path.write_text(html.replace("</head>", style + "</head>").replace("<main>", "<main>" + extra))


if __name__ == "__main__":
    report(Path(argv[1]))
