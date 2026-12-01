"""Render the two physical controls from the frozen run and the analytic footpoint maps."""
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from footpoint_order import grid, maps

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "autoresearch/loop-261130-1749"
mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "ra-physical-controls",
                     "font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.labelcolor": "#293648"})


def main():
    results = json.loads((RUN / "confirmation.json").read_text())["omission"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.6, 4.8), gridspec_kw={"width_ratios": [1.5, 1]})
    fig.subplots_adjust(left=0.185, right=0.91, bottom=0.21, top=0.78, wspace=0.32)
    fig.suptitle("What can ordinary physics remember?", x=0.052, y=0.97, ha="left",
                 fontsize=19, fontweight="bold", color="#182638")
    left.set_title("Omitted tone identification", loc="left", pad=16, fontweight="bold")
    cases = [(0, 6), (1, 5), (0, 5), (1, 6)]
    left.axvline(50, color="#8794a0", linestyle="--", linewidth=1)
    left.axhline(1.5, color="#d4dbe0", linewidth=0.8)
    colors = {"raw": "#c36729", "corrected": "#216681"}
    for index, (reversed_mapping, delay) in enumerate(cases):
        row = results[f"reverse={reversed_mapping},delay={delay},slot=6"]
        for mode, offset in (("raw", -0.11), ("corrected", 0.11)):
            stats = row[mode]
            mean = stats["mean"]
            interval = np.array([[mean-stats["lower"]], [stats["upper"]-mean]]) * 100
            left.errorbar(mean*100, index+offset, xerr=interval, fmt="o", color=colors[mode],
                          markersize=5.5, linewidth=1.4, capsize=3)
    left.set_yticks(range(4), ["Original rule, 6 slots", "Reversed rule, 5 slots",
                               "Original rule, 5 slots", "Reversed rule, 6 slots"])
    left.set(xlim=(0, 100), ylim=(3.55, -0.55), xlabel="Correct on silent trials (%)")
    left.set_xticks([0, 25, 50, 75, 100])
    left.legend(handles=[Line2D([0], [0], color=color, marker="o", linestyle="none", label=label)
                         for color, label in ((colors["raw"], "Raw"), (colors["corrected"], "Echo removed"))],
                loc="upper left", bbox_to_anchor=(-0.02, -0.2), frameon=False, ncol=2)
    left.spines["left"].set_visible(False)
    left.tick_params(axis="y", length=0)
    right.set_title("Magnetic twist order", loc="left", pad=16, fontweight="bold")
    points = grid(48)
    ab, ba = maps(points, 1)
    distance = np.linalg.norm(ab-ba, axis=-1)
    levels = np.linspace(0, 1.2, 9)
    contour = right.contourf(points[..., 0], points[..., 1], distance, levels=levels,
                             cmap="viridis", extend="max")
    right.scatter([-0.5, 0.5], [0, 0], c="white", marker="+", s=60, linewidth=1)
    right.set_aspect("equal")
    right.set(xlabel="Footpoint x (twist widths)", ylabel="Footpoint y", xticks=[-1, 0, 1], yticks=[-1, 0, 1])
    bar = fig.colorbar(contour, ax=right, fraction=0.045, pad=0.04, ticks=[0, 0.6, 1.2])
    bar.set_label("Endpoint separation (twist widths)")
    output = ROOT / "research/physical-controls.svg"
    fig.savefig(output, metadata={"Date": None})
    output.write_text("\n".join(line.rstrip() for line in output.read_text().splitlines()) + "\n")
    plt.close(fig)


if __name__ == "__main__":
    main()
