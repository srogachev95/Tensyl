"""Plot the cold-process memory and warm median at matched nominal loads."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from .circle_score import results
from .figure import BLUE, INK, RUST, TEAL
from .score import timings

TARGET = Path(__file__).with_name("nominal.svg")
METHODS = {
    "common": ("Common 36", RUST),
    "split6": ("Split 6/14", TEAL),
    "split8": ("Split 8/20", BLUE),
}
MARKS = {"inward": "o", "outward": "^"}


def plot():
    mpl.rcParams.update({"svg.hashsalt": "six-land-cost", "font.size": 10, "text.color": INK})
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.1))
    fig.subplots_adjust(top=0.80, left=0.07, right=0.98, wspace=0.22, bottom=0.29)
    for ax, title in zip(axes, ("Warm median (ms)", "First process peak (MiB)"), strict=True):
        ax.set_title(title, loc="left", color=INK, weight="bold", pad=12)
        ax.set_xlabel("Absolute load difference from split 10/28 (ppm)", color=INK, labelpad=9)
        ax.set_xticks(range(1, 6))
        ax.tick_params(colors=INK, which="both", length=0, pad=6)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="both", color="#dce5ea", linewidth=0.8)
    for (name, side), case in timings():
        if case["unresolved"]:
            raise ValueError("Report unresolved trials before plotting.")
        for ax, y in zip(axes, (1e3 * case["median_s"], case["cold_bytes"] / 2**20), strict=True):
            ax.scatter(
                case["error_ppm"],
                y,
                marker=MARKS[side],
                s=90,
                facecolor=METHODS[name][1] if side == "inward" else "white",
                edgecolor=METHODS[name][1],
                linewidth=1.8,
                clip_on=False,
            )
    for ax in axes:
        ax.margins(x=0.12, y=0.15)
        ax.set_ylim(bottom=0)
    labels = [Line2D([], [], label=k, color=c, linewidth=3) for k, c in METHODS.values()]
    labels.extend(
        Line2D(
            [],
            [],
            label=side.title(),
            marker=m,
            color=INK,
            linestyle="none",
            markerfacecolor=INK if side == "inward" else "white",
            markersize=8,
        )
        for side, m in MARKS.items()
    )
    fig.legend(handles=labels, loc="lower center", ncol=5, frameon=False)
    return fig


def full_circle():
    """Keep the two workloads separate so the slower drawing retains its scale."""
    methods = {
        "common": ("Common 18", RUST, "D"),
        "split4": ("Split 4/10", TEAL, "o"),
        "split5": ("Split 5/12", "#735095", "^"),
        "split6": ("Split 6/14", BLUE, "s"),
        "split8": ("Split 8/20", INK, "P"),
    }
    mpl.rcParams.update({"svg.hashsalt": "full-circle-cost", "font.size": 10, "text.color": INK})
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 6.9), sharex=True)
    fig.subplots_adjust(top=0.88, left=0.105, right=0.97, wspace=0.23, hspace=0.22, bottom=0.20)
    for j, (drawing, stats) in enumerate(results()):
        title = "One 0.75 in strip" if drawing == "single" else "Six strips, one widened to 1.25 in"
        axes[0, j].set_title(title, loc="left", color=INK, weight="bold", pad=15)
        for axis, key, scale in zip(
            axes[:, j], ("median_s", "cold_bytes"), (1000, 1 / 2**20), strict=True
        ):
            axis.set_xscale("symlog", linthresh=1)
            axis.set_xlim(-0.25, 200)
            axis.set_xticks([0, 1, 5, 10, 50, 100], ["0", "1", "5", "10", "50", "100"])
            axis.tick_params(colors=INK, which="both", length=0, pad=6)
            axis.spines[:].set_visible(False)
            axis.set_axisbelow(True)
            axis.grid(color="#dce5ea", lw=0.8)
            for name, r in stats.items():
                if not r["passed"]:
                    raise ValueError("Resolve or mark failed readings before plotting.")
                _, color, mark = methods[name]
                axis.scatter(
                    r["error_ppm"], r[key] * scale, s=72, color=color, marker=mark, zorder=3
                )
            axis.margins(y=0.12)
            axis.set_ylim(bottom=0)
    axes[0, 0].set_ylabel("Warm median (ms)", color=INK, labelpad=8)
    axes[1, 0].set_ylabel("First process peak (MiB)", color=INK, labelpad=8)
    fig.text(0.535, 0.1, "Absolute first-load difference from split 8/20 (ppm)", ha="center")
    labels = [
        Line2D([], [], label=name, color=c, marker=m, markersize=8, linestyle="none")
        for name, c, m in methods.values()
    ]
    fig.legend(handles=labels, loc="lower center", ncol=5, frameon=False)
    return fig


def assembly(suite="assembly"):
    """Compare only trials that passed every reading on their drawing."""
    from .assembly_score import results as trials

    mpl.rcParams.update({"svg.hashsalt": "assembly-cost", "font.size": 10, "text.color": INK})
    fig, axes = plt.subplots(2, 4, figsize=(12.3, 6.75), sharex=True, sharey="row")
    fig.subplots_adjust(top=0.86, left=0.08, right=0.977, wspace=0.14, hspace=0.17, bottom=0.22)
    titles = ["Six lands, inward", "Six lands, outward", "One narrow strip", "One strip widened"]
    for j, ((_, stats), title) in enumerate(zip(trials(suite), titles, strict=True)):
        axes[0, j].set_title(title, loc="left", color=INK, weight="bold", pad=14)
        for axis, key, scale in zip(
            axes[:, j], ("median_s", "cold_bytes"), (1000, 1 / 2**20), strict=True
        ):
            axis.set_xscale("symlog", linthresh=1)
            axis.set_xlim(-0.36, 1900)
            axis.set_xticks([0, 1, 10, 100, 1000], ["0", "1", "10", "100", "1,000"])
            axis.tick_params(colors=INK, which="both", length=0, pad=6)
            axis.spines[:].set_visible(False)
            axis.set_axisbelow(True)
            axis.grid(color="#dce5ea", lw=0.8)
            passing = [(k, r) for k, r in stats.items() if r["passed"]]
            best = min((r for k, r in passing if k != "common"), key=lambda v: v["median_s"])
            for k, row in passing:
                color, shape, size = (BLUE, "o", 38)
                if row is best:
                    color, shape, size = TEAL, "s", 78
                if k == "common":
                    color, shape, size = RUST, "D", 75
                axis.scatter(
                    row["error_ppm"],
                    row[key] * scale,
                    color=color,
                    marker=shape,
                    s=size,
                    edgecolor="white",
                    linewidth=0.7,
                    zorder=3,
                )
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_yticks(
        [50, 100, 200, 400, 800, 1600], ["50", "100", "200", "400", "800", "1,600"]
    )
    axes[0, 0].set_ylabel("Warm median (ms)", color=INK, labelpad=8)
    axes[1, 0].set_ylim(bottom=0)
    axes[1, 0].set_ylabel("First process peak (MiB)", color=INK, labelpad=8)
    fig.text(
        0.52,
        0.949,
        "Fixed angular spaces  /  24 meridian elements  /  one thread",
        ha="center",
        weight="bold",
        fontsize=13,
    )
    fig.text(
        0.52,
        0.108,
        "Absolute first-load difference (ppm) from split 10/28 on the repeated sector "
        "and 8/20 on the full circle",
        ha="center",
    )
    labels = [
        Line2D([], [], label=name, color=c, marker=m, markersize=8, linestyle="none")
        for name, c, m in (
            ("Common, cubic stock", RUST, "D"),
            ("Fastest passing split", TEAL, "s"),
            ("Other passing split", BLUE, "o"),
        )
    ]
    fig.legend(handles=labels, loc="lower center", ncol=3, frameon=False)
    return fig


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--circle", action="store_true")
    group.add_argument("--assembly", action="store_true")
    group.add_argument("--mirror", action="store_true")
    args = parser.parse_args()
    path, draw = TARGET, plot
    if args.circle:
        path, draw = TARGET.with_name("circle.svg"), full_circle
    if args.assembly:
        path, draw = TARGET.with_name("assembly.svg"), assembly
    if args.mirror:
        path = TARGET.with_name("mirror.svg")
        fig = assembly("mirror")
    else:
        fig = draw()
    fig.savefig(path, metadata={"Date": None})
    path.write_text("".join(line.rstrip() + "\n" for line in path.read_text().splitlines()))
