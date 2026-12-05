"""Show paired recovery ranges over the fixed PRF mismatch scenarios."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi904_prf_mismatch import OUT
from science.multiplanet.two_sector import read


def main():
    rows = read(OUT / "summary.json")["recovery"]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True, layout="constrained")
    groups = [(d, s) for d in ("measured_prf", "measured_aperture") for s in ("target", "neighbor")]
    labels = ["PRF dose · TOI-904", "PRF dose · Gaia neighbour",
              "Aperture dose · TOI-904", "Aperture dose · Gaia neighbour"]
    colors = ["#25788b", "#a34e2f"]
    for ax, label, metric in zip(axes, ("Correct higher score", "Correct supported assignment"),
                                 ("correct_picks", "correct_supported"), strict=True):
        for i, (condition, source) in enumerate(groups):
            group = [r for r in rows if r["condition"] == condition and r["injected_source"] == source]
            nominal = next(r[metric] for r in group if r["scenario"] == "nominal")
            changed = np.array([r[metric] for r in group if r["scenario"] != "nominal"])
            ax.hlines(i, changed.min(), changed.max(), linewidth=2.5, color=colors[i % 2])
            ax.scatter(changed, np.full(len(changed), i), color=colors[i % 2], alpha=.22, s=20)
            ax.scatter(nominal, i, marker="D", color="#1c2733", s=31, zorder=4)
        ax.set(xlim=(-2, 65), xticks=[0, 15, 30, 45, 63], xlabel="Count out of 63 schedules", title=label)
        ax.grid(axis="x", alpha=.22)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set(yticks=range(4), yticklabels=labels, ylim=(3.5, -.5))
    fig.text(.5, -.035, "Diamonds show the nominal fit. Coloured ranges span the 12 perturbed injections.",
             ha="center", fontsize=9)
    fig.savefig(OUT / "mismatch-recovery.png", dpi=250, bbox_inches="tight")


if __name__ == "__main__":
    main()
