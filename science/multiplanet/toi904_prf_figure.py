"""Plot the recorded PRF fit scores against the frozen and control phases."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi904_prf import OUT
from science.multiplanet.two_sector import read


def main():
    result = read(OUT / "results.json")
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.7), layout="constrained")
    panels = (("Frozen 2.543-day signal", "frozen_clock"), ("Known TOI-904 b", "known_b"))
    for ax, (title, key) in zip(axes, panels, strict=True):
        data = result[key]
        phases = data["phase_controls"]
        x = (np.array([r["phase"] for r in phases]) + .5) % 1 - .5
        rank = data["best_score_rank"]
        ax.axvline(0, color=".35", linestyle=":", linewidth=1)
        order = np.argsort(x)
        for source, label, color in (("target", "TOI-904", "#2a7086"), ("neighbor", "Gaia neighbour", "#a55834")):
            y = np.array([r["outcome"]["fits"][source]["improvement"] if r["outcome"] else np.nan
                          for r in phases])
            ax.plot(x[order], y[order], color=color, linewidth=1.1, label=label)
            ax.scatter(0, y[0], color=color, zorder=5, s=23)
        ax.set(title=f"{title} · rank {rank['rank']}/{rank['valid_offsets']}",
               xlabel="Phase shift (orbital cycles)", ylabel="Fit improvement",
               xlim=(-.5, .5))
        ax.margins(y=.20)
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(OUT / "phase-controls.png", dpi=250)


if __name__ == "__main__":
    main()
