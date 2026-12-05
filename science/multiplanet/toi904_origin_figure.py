"""Plot the frozen-phase TOI-904 residual and known-planet control images."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.toi904_origin import OUT
from science.multiplanet.two_sector import read


def main():
    result = read(OUT / "pixels.json")
    region = np.array(result["region"])
    aperture = np.array(result["aperture"])
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), layout="constrained")
    panels = (("2.543-day residual", result["frozen_clock"]), ("Known TOI-904 b", result["known_b"]))
    for ax, (title, row) in zip(axes, panels, strict=True):
        if row["image"] is None:
            ax.text(.5, .5, "Insufficient covered events", transform=ax.transAxes, ha="center")
            ax.set_axis_off()
        else:
            image = np.array(row["image"], dtype=float)
            limit = np.nanmax(abs(image[region]))
            display = ax.imshow(image, origin="lower", vmin=-limit, vmax=limit, cmap="RdBu_r")
            ax.contour(aperture, levels=[.5], colors="#283135", linewidths=.8)
            for source in result["sources"]:
                if source["source_id"] != result["target_gaia"]:
                    ax.plot(*source["xy"], "o", markerfacecolor="none", markeredgecolor="#231f20", ms=5)
            ax.plot(*result["target_xy"], marker="+", color="#00835d", ms=11, mew=2, label="Target")
            if row["peak_xy"] is not None:
                ax.plot(*row["peak_xy"], marker="x", color="#490e79", ms=8, label="Peak deficit")
            ax.set(xlabel="Cutout column (pixels)", ylabel="Cutout row (pixels)")
            ax.legend(loc="upper right", fontsize=8)
            fig.colorbar(display, ax=ax, shrink=.8, label="Flux deficit (e⁻/s)")
        ax.set_title(f"{title} · {row['controls'][0]['events']} windows")
    fig.savefig(OUT / "difference-images.png", dpi=250)


if __name__ == "__main__":
    main()
