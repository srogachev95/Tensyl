"""Plot two decisions that would be hard to see in a table of absolute loads."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .review import curve, rows

TARGET = Path(__file__).resolve().parents[2] / "docs/assets/validation/wavelet-lands.svg"
INK = "#162e46"
RUST = "#bd4526"
TEAL = "#007467"
BLUE = "#4460ad"


def figure():
    mpl.rcParams.update(
        {
            "svg.hashsalt": "six-lands",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "axes.titleweight": "bold",
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": "#B6C7D7",
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.6, 4.9))
    fig.subplots_adjust(top=0.81, left=0.08, right=0.975, wspace=0.24, bottom=0.26)
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dce5ea", lw=0.8)
        ax.tick_params(length=0, pad=6)
    left.set_title("Thicker lands delay buckling here", loc="left", pad=32)
    right.set_title("The buckle changes shape", loc="left", pad=32)
    left.text(
        0, 1.06, "Design 1  /  4 in wide  /  gain over 0.200 in (kip)", transform=left.transAxes
    )
    right.text(0, 1.06, "Design 3  /  6 × 0.325 in  /  first load (kip)", transform=right.transAxes)
    matrix, choices = rows("matrix"), rows("choices")
    left.axhline(0, color="#9facba", lw=1.1)
    for data, name, color, mark, caption in [
        (matrix, "plain48", RUST, "s", "Plain Fourier 48"),
        (matrix, "wave", BLUE, "^", "Wavelets on plain 24"),
        (choices, "grow", TEAL, "o", "Adaptive on enriched 24"),
        (matrix, "split10", INK, "+", "Split reference"),
    ]:
        c = curve(data, name)
        x = [r["thickness"] for r in c]
        y = [r["kip"] - c[0]["kip"] for r in c]
        left.plot(
            x,
            y,
            color=color,
            marker=mark,
            ms=8 if mark == "+" else 5,
            lw=0 if mark == "+" else 2.2,
            label=caption,
        )
    left.set(
        xticks=np.arange(0.2, 0.401, 0.05),
        yticks=np.arange(-150, 151, 50),
        ylim=(-170, 175),
        xlabel="Land thickness (in)",
    )
    left.legend(frameon=False, ncol=2, fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.21))
    audit = [
        r for r in rows("audit") if r["design"] == 3 and r["thickness"] == 0.325 and r["width"] == 6
    ]
    limit = next(r["kip"] for r in audit if r["name"] == "split10")
    right.axhline(limit, color=INK, lw=1.4, ls="--", label=f"Split  {limit:.2f}")
    for name, color, caption in [("deep", BLUE, "Add wavelets"), ("grow", TEAL, "Allow both")]:
        c = [r for r in audit if r["name"] == name]
        right.plot(
            [r["step"] for r in c], [r["kip"] for r in c], color=color, lw=2.2, label=caption
        )
        for r in c:
            right.plot(
                r["step"],
                r["kip"],
                marker="o",
                ms=7,
                mew=1.6,
                mec=color,
                mfc=color if r["phase"] == 3 else "white",
            )
    right.set(xlabel="Refinements after enriched order 24", xticks=range(7), ylim=(573.22, 576.12))
    right.text(
        6.05,
        575.84,
        "Open circles repeat at every seam.\nFilled circles alternate sign.",
        va="top",
        ha="right",
        fontsize=9,
    )
    right.legend(
        frameon=False,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.21),
        fontsize=9,
        columnspacing=1.2,
    )
    return fig


if __name__ == "__main__":
    figure().savefig(TARGET, metadata={"Date": None})
    # Matplotlib leaves trailing blanks on each segment of an SVG path.
    lines = TARGET.read_text().splitlines()
    TARGET.write_text("".join(line.rstrip() + "\n" for line in lines))
