"""Plot the two archived-clock stacks and their paired sector depths."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi904_refined_stack import OUT
from science.multiplanet.two_sector import read


def main():
    result = read(OUT / "results.json")
    fig, (depths, controls) = plt.subplots(1, 2, figsize=(9.5, 3.8), layout="constrained")
    rows = result["sector_comparison"]
    x = np.arange(len(rows))
    phase = (np.arange(64) / 64 + .5) % 1 - .5
    order = np.argsort(phase)
    for name, label, color, marker in (
        ("original", "Original clock", "#82634b", "o"),
        ("refined", "Three-sector refined clock", "#206e85", "D"),
    ):
        depths.scatter(x, [row[f"{name}_depth_ppm"] for row in rows], color=color, marker=marker, label=label)
        y = np.array(result[name]["phase_means"])
        controls.plot(phase[order], y[order], label=label, color=color, linewidth=1.2)
        controls.scatter(0, y[0], color=color, marker=marker, zorder=4)
    for position, row in enumerate(rows):
        depths.plot([position, position], [row["original_depth_ppm"], row["refined_depth_ppm"]],
                    linewidth=.8, color=".7", zorder=0)
    depths.set(xticks=x, xticklabels=[row["sector"] for row in rows], xlabel="TESS sector",
               ylabel="Median signed depth (ppm)", title="Paired sector depths")
    controls.set(xlabel="Common phase shift (cycles)", ylabel="Sector-balanced depth (ppm)",
                 title="Comparison with phase controls")
    controls.axvline(0, color=".5", linewidth=.8, linestyle=":")
    for ax in (depths, controls):
        ax.axhline(0, color=".65", linewidth=.7)
        ax.spines[["top", "right"]].set_visible(False)
    depths.legend(frameon=False, fontsize=8)
    fig.savefig(OUT / "phase-comparison.png", dpi=250)


if __name__ == "__main__":
    main()
