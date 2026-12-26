"""Plot the cold-process memory and warm median at matched nominal loads."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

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


if __name__ == "__main__":
    plot().savefig(TARGET, metadata={"Date": None})
    TARGET.write_text("".join(line.rstrip() + "\n" for line in TARGET.read_text().splitlines()))
