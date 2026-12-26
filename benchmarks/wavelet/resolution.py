"""Plot the two length-sensitive strips and the separate outward discrepancy."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .figure import BLUE, INK, RUST, TARGET, TEAL
from .review import rows


def plot():
    mpl.rcParams.update({"svg.hashsalt": "land-resolution", "font.size": 10, "text.color": INK})
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    fig.subplots_adjust(left=0.072, bottom=0.24, top=0.79, right=0.976, wspace=0.62)
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=INK, length=0, pad=7)
        ax.set_axisbelow(True)
    fig.text(0.072, 0.91, "Design 2    •    8 in land, reversed offset", weight="bold", size=12)
    fig.text(0.072, 0.843, "Change in first load from 24 elements (kip)")
    left.grid(axis="y", color="#dce5ea")
    left.set_xticks(range(5), ["24", "48", "96", "192", "384"])
    left.set_xlabel("Elements along the length", color=INK, labelpad=10)
    left.set_xlim(-0.08, 5.1)
    left.set_ylim(-91, 3)
    left.set_yticks([0, -20, -40, -60, -80])
    for side, color in [("inward", BLUE), ("outward", TEAL)]:
        (row,) = [
            r
            for r in rows("assembly/length")
            if r["design"] == 2
            and r["side"] == side
            and r["width"] == 8
            and r["thickness"] == 0.18
            and r["eccentricity"] == 1
        ]
        load = np.array([1000 * r["factor"] for r in row["history"] if r["order"] == 36])
        left.plot(range(5), load - load[0], "o-", color=color, lw=2, ms=6)
        left.text(
            4.14, load[-1] - load[0], side.capitalize(), va="center", color=color, weight="bold"
        )
    fig.text(0.545, 0.91, "Design 1    •    4 in land, outward ribs", weight="bold", size=12)
    fig.text(0.545, 0.843, "First load after changing one term on 48 elements (kip)")
    (result,) = [
        r for r in rows("assembly/outward") if r["side"] == "outward" and r["elements"] == 48
    ]
    vals = [result["nominal"]["kip"]] + [
        result["change"][k]["kip"]
        for k in ("omit_moments", "omit_hoop", "region_N11", "average_N11")
    ]
    labels = [
        "Full calculation",
        "Omit moments",
        "Omit hoop force",
        "Mean by material",
        "One overall mean",
    ]
    right.set_yticks(range(5), labels)
    right.set_xlim(3830, 4540)
    right.set_xticks([3900, 4100, 4300, 4500])
    right.set_ylim(4.5, -0.75)
    right.grid(axis="y", color="#dce5ea")
    right.axvline(result["source_kip"], color=RUST, ls="--", lw=1.4)
    right.text(result["source_kip"] + 12, -0.35, "STAGS   4,077", color=RUST, weight="bold")
    for i, v in enumerate(vals):
        right.plot(v, i, "o", ms=8, color=INK if i == 0 else TEAL)
        right.text(v + 20, i, f"{v:,.1f}", va="center")
    right.set_xlabel("First load (kip)", color=INK, labelpad=10)
    fig.text(
        0.072,
        0.033,
        "The two means redistribute axial force at fixed total thrust. "
        "Only the last one changes the load share carried by the land.",
        size=9,
    )
    target = TARGET.with_name("land-resolution.svg")
    fig.savefig(target, metadata={"Date": None})
    target.write_text("".join(line.rstrip() + "\n" for line in target.read_text().splitlines()))
    return fig


if __name__ == "__main__":
    plot()
