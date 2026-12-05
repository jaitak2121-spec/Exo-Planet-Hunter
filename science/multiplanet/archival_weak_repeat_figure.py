"""Plot the recorded phase-control statistics for the two archival clocks."""
import matplotlib.pyplot as plt
import numpy as np

from science.multiplanet.archival_weak_repeat import OUT, phase_rank, valid_depth
from science.multiplanet.two_sector import read


def main():
    data = read(OUT / "results.json")["hosts"]
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "svg.hashsalt": "archival-weak-repeat"})
    fig, axes = plt.subplots(2, len(data), figsize=(10, 6), sharex=True, layout="constrained")
    for i, host in enumerate(data):
        controls = host["phase_controls"]
        phase = np.array([row["phase"] for row in controls])
        phase = (phase + .5) % 1 - .5
        order = np.argsort(phase)
        ax = axes[0, i]
        for j, sector in enumerate(host["sectors"]):
            depth = np.array([valid_depth(row["sectors"][j]) for row in controls], dtype=float)
            ax.plot(phase[order], depth[order], label=f"Sector {sector['coverage']['sector']}")
            ax.scatter(0, depth[0], s=22, zorder=4)
        ax.axhline(0, color=".65", linewidth=.7)
        ax.legend(frameon=False, loc="upper right", fontsize=8)
        ax.set_title(f"{host['host']} · {host['clock']['period_days']:.6f} d")
        ax.set_ylabel("Median depth (ppm)")
        joint = [row["joint_ppm"] for row in controls]
        ax = axes[1, i]
        summary = phase_rank(joint)
        ax.plot(phase[order], np.array(joint, dtype=float)[order], color="#345575")
        if summary["rank"] is not None:
            ax.scatter(0, joint[0], s=32, color="#ab3c31", zorder=4,
                       label=f"Frozen phase rank {summary['rank']}/{summary['valid_offsets']}")
            ax.legend(frameon=False, loc="upper right", fontsize=8)
        ax.axhline(0, color=".65", linewidth=.7)
        ax.set(xlabel="Phase shift (orbital cycles)", ylabel="Sum of sector depths (ppm)")
        for ax in axes[:, i]:
            ax.margins(y=.19)
            ax.axvline(0, linestyle=":", color="#ab3c31", linewidth=1)
    for extension in ("png", "svg"):
        file = OUT / f"phase-controls.{extension}"
        fig.savefig(file, dpi=240)
        if extension == "svg":
            file.write_text("\n".join(line.rstrip() for line in file.read_text().splitlines()) + "\n")


if __name__ == "__main__":
    main()
