"""Render the HD 23472 residual and known-planet difference images."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

from science.multiplanet.hd23472_sector69_origin import OUT, read


def main():
    data = read(OUT / "pixels.json")
    residual = data["difference"]
    target = next(s for s in data["sources"] if s["source_id"] == data["target_gaia"])
    neighbor = min((s for s in data["sources"] if s != target),
                   key=lambda s: np.linalg.norm(np.subtract(s["xy"], target["xy"])))
    known = data["known_planet_controls"]["HD 23472 f"]
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.0), layout="constrained")
    for ax, row, title in zip(axes[:2], (residual, known),
                              ("6.556-day residual", "Known planet f"), strict=True):
        image = np.array(row["image"], dtype=float)
        scale = float(np.nanmax(np.abs(image[3:8, 4:9])))
        shown = ax.imshow(image, origin="lower", cmap="PuOr_r",
                          norm=TwoSlopeNorm(vmin=-scale, vcenter=0, vmax=scale))
        fig.colorbar(shown, ax=ax, location="bottom", shrink=.82, label="Out − in (electrons/s)")
        ax.set_title(title)
    shown = axes[2].imshow(residual["bootstrap_counts"], origin="lower", cmap="Greys")
    fig.colorbar(shown, ax=axes[2], location="bottom", shrink=.82, label="Peak count out of 500 draws")
    axes[2].set_title("Residual peak stability")
    for ax in axes:
        ax.scatter(*target["xy"], marker="+", s=135, c="#00a4ae", linewidth=1.7, label="HD 23472")
        ax.scatter(*neighbor["xy"], marker="x", s=60, c="#da4574", linewidth=1.5, label="Gaia neighbor")
        ax.set(xlim=(3.5, 8.5), ylim=(2.5, 7.5), xlabel="Cutout pixel x")
    axes[0].set_ylabel("Cutout pixel y")
    axes[2].legend(loc="upper left", fontsize=8)
    fig.suptitle("HD 23472 · TESS sector 69")
    fig.savefig(OUT / "difference-images.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
