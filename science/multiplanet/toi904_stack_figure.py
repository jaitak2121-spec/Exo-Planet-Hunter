"""Plot the added sectors and the fixed-clock phase controls."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi904_stack import OUT
from science.multiplanet.two_sector import read


def main():
    results = read(OUT / "results.json")
    fig, (ax, controls) = plt.subplots(1, 2, figsize=(9.8, 4), layout="constrained")
    primary = results["primary"]
    for group, label, color, marker in (
        (results["added"], "Additional sectors", "#296c83", "o"),
        (results["historical"], "Previously checked", "#8c552c", "D"),
    ):
        used = [row for row in group if row["included"]]
        ax.scatter([row["sector"] for row in used], [row["samples"][0]["median_ppm"] for row in used],
                   color=color, label=label, marker=marker, s=29)
    ax.axhline(0, color=".55", linewidth=.8)
    if primary["sectors"]:
        ax.axhline(primary["common"]["statistic_ppm"], color="#296c83", linewidth=1, linestyle="--")
    ax.set(xlabel="TESS sector", ylabel="Median signed depth (ppm)", title="Depths at the frozen clock")
    ax.legend(frameon=False, fontsize=8)
    phase = (np.arange(64) / 64 + .5) % 1 - .5
    order = np.argsort(phase)
    for key, label, color in (
        ("primary", "Additional sectors", "#296c83"),
        ("descriptive_all_post_search", "Plus sectors 27 and 38", "#8c552c"),
    ):
        row = results[key]
        if not row["sectors"]:
            continue
        y = np.array(row["phase_means"])
        controls.plot(phase[order], y[order], color=color, label=label, linewidth=1.2)
        controls.scatter(0, y[0], s=27, color=color, zorder=5)
    controls.axvline(0, color=".5", linewidth=.8, linestyle=":")
    controls.axhline(0, color=".65", linewidth=.7)
    controls.set(xlabel="Common phase shift (cycles)", ylabel="Sector-balanced depth (ppm)",
                 title="Observed stack versus shifted phases")
    controls.legend(frameon=False, fontsize=8)
    for panel in (ax, controls):
        panel.spines[["top", "right"]].set_visible(False)
        panel.margins(y=.16)
    fig.savefig(OUT / "phase-controls.png", dpi=250)


if __name__ == "__main__":
    main()
