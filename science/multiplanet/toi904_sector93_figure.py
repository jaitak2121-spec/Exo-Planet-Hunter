"""Plot the sector 93 difference image and two fixed-position PRF controls."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi904_sector93_origin import OUT
from science.multiplanet.two_sector import read


def main():
    result = read(OUT / "pixels.json")
    fig, (image_ax, score_ax) = plt.subplots(1, 2, figsize=(9.6, 4), layout="constrained")
    site = result["results"]["refined"]
    diff = site["difference"]
    image = np.array(diff["image"], dtype=float)
    limit = np.nanmax(np.abs(image[np.array(result["region"])]))
    display = image_ax.imshow(image, origin="lower", vmin=-limit, vmax=limit, cmap="RdBu_r")
    image_ax.contour(result["aperture"], levels=[.5], colors=".2", linewidths=.7)
    for name, marker, color, label in (("target", "+", "#008568", "TOI-904"),
                                        ("neighbor", "o", "#58198a", "Gaia neighbour")):
        image_ax.plot(*result["compared_positions"][name], marker=marker, mfc="none", color=color,
                      ms=8, mew=1.5, linestyle="none", label=label)
    image_ax.plot(*diff["peak_xy"], marker="x", color="#111827", ms=7, linestyle="none", label="Peak deficit")
    image_ax.set(title="Refined-phase difference image", xlabel="Cutout column", ylabel="Cutout row")
    image_ax.legend(frameon=True, fontsize=8)
    fig.colorbar(display, ax=image_ax, shrink=.76, label="Flux deficit (e⁻/s)")
    rows = site["prf_fit"]["phase_controls"]
    phase = (np.array([r["phase"] for r in rows]) + .5) % 1 - .5
    order = np.argsort(phase)
    for name, color, label in (("target", "#217088", "TOI-904"), ("neighbor", "#a65e31", "Gaia neighbour")):
        score = np.array([r["outcome"]["fits"][name]["improvement"] if r["outcome"] else np.nan for r in rows])
        score_ax.plot(phase[order], score[order], color=color, linewidth=1.1, label=label)
        score_ax.scatter(0, score[0], color=color, s=28, zorder=4)
    score_ax.axvline(0, color=".50", linestyle=":", linewidth=.8)
    score_ax.set(title="Calibrated fits at shifted phases", xlabel="Phase shift (cycles)",
                 ylabel="Improvement over flat background")
    score_ax.legend(frameon=False, fontsize=8)
    score_ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(OUT / "pixel-diagnostics.png", dpi=250)


if __name__ == "__main__":
    main()
