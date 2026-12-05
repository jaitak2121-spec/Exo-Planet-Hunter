"""Plot source recovery at each measured-depth calibration scale."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi904_prf_injection import OUT
from science.multiplanet.two_sector import read


def main():
    rows = read(OUT / "summary.json")["other_phases"][1:]
    labels = ["PRF depth", "Aperture depth", "Known-b scale"]
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(8, 3.9), layout="constrained")
    for i, (source, name, color) in enumerate(
        (("target", "TOI-904 injection", "#29768a"), ("neighbor", "Gaia neighbour injection", "#a65a37"))
    ):
        group = [r for r in rows if r["injected_source"] == source]
        correct = np.array([r[source + "_picks"] for r in group])
        supported = np.array([r[source + "_supported"] for r in group])
        pos = x + (i - .5) * .36
        ax.bar(pos, correct, width=.33, color=color, alpha=.24)
        bars = ax.bar(pos, supported, width=.33, color=color, label=name)
        ax.bar_label(bars, padding=3, labels=[str(n) for n in supported], fontsize=9)
    ax.set(ylim=(0, 70), xticks=x, xticklabels=labels, ylabel="Correct source picks (out of 63)",
           title="TOI-904 sector 27 pixel injection recovery")
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(.5, -.035, "Solid bars count picks that also pass the phase controls and event resampling.",
             ha="center", fontsize=9)
    fig.savefig(OUT / "source-recovery.png", dpi=250, bbox_inches="tight")


if __name__ == "__main__":
    main()
