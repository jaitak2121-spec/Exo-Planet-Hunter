"""Generate vector and raster Phase 3 figures from recorded results."""

import argparse
from io import StringIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import PercentFormatter
import numpy as np

from science.benchmark.summarize import summarize

COLORS = ("#a94e2b", "#00689d", "#35785d", "#75499d")
MARKERS = ("o", "s", "^", "D")
LABELS = ("Nearest", "Reflected", "Truncated", "Biweight")


def frame(axis, percent=False):
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#ccd2d8", alpha=0.65)
    axis.set_axisbelow(True)
    if percent:
        axis.yaxis.set_major_formatter(PercentFormatter(1.0))


def save(fig, directory, name):
    directory.mkdir(exist_ok=True)
    fig.savefig(directory / f"{name}.png", dpi=220)
    vector = StringIO()
    fig.savefig(vector, format="svg", dpi=220, metadata={"Date": None})
    clean_lines = (line.rstrip() for line in vector.getvalue().splitlines())
    (directory / f"{name}.svg").write_text("\n".join(clean_lines) + "\n")
    plt.close(fig)


def ranges(axis, x, cells, color, marker, label):
    estimates = np.asarray([np.nan if row["estimate"] is None else row["estimate"] for row in cells])
    axis.plot(x, estimates, marker=marker, color=color, lw=1.25, ms=4.5, label=label)
    for position, row in zip(x, cells):
        if row["lower"] is not None:
            axis.vlines(position, row["lower"], row["upper"], color=color, lw=1, alpha=0.8)


def benchmark_figure(directory, summary, observations):
    fig, (scatter, bars) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    observations = [r for r in observations if r["method"] == "reflect" and "reference_period_days" in r]
    styles = {"recovered": ("Recovered", "#0073a1", "o"), "incorrect_period": ("Incorrect period", "#a94e2b", "x"),
              "outside_grid": ("Outside search grid", "#4b4f52", "^")}
    for outcome, (label, color, marker) in styles.items():
        rows = [r for r in observations if r["outcome"] == outcome]
        scatter.scatter([r["reference_period_days"] for r in rows], [r["period_days"] for r in rows],
                        label=f"{label} ({len(rows)})", color=color, marker=marker, zorder=3)
    scatter.plot([0.35, 10], [0.35, 10], ls="--", color="#818890", label="Equal periods")
    scatter.set(xscale="log", yscale="log", xlabel="Reference orbital period (days)",
                ylabel="Blind BLS period (days)", title="A  Period agreement with reflected padding")
    scatter.legend(loc="upper left", frameon=False, fontsize=8)
    positions = np.arange(len(summary["methods"]))
    for i, (key, title, color) in enumerate((
        ("period_only_default", "Default period only", "#a3c2d3"),
        ("full_supplemental", "Period + epoch, supplemental", "#205572"),
    )):
        cells = [summary["benchmark"][m][key] for m in summary["methods"]]
        x = positions + (i - 0.5) * 0.28
        bars.bar(x, [c["estimate"] for c in cells], width=0.27, color=color, label=title, zorder=2)
        for pos, cell in zip(x, cells):
            bars.vlines(pos, cell["lower"], cell["upper"], color="#242f3a", lw=1.1, zorder=3)
            bars.text(pos, cell["estimate"] - 0.08, f'{cell["k"]}/{cell["n"]}', ha="center",
                      fontsize=8, color="#172c3d" if i == 0 else "white", zorder=4)
    bars.set_xticks(positions, LABELS)
    bars.set(ylim=(0, 1.04), ylabel="Fraction of confirmed targets", title="B  Benchmark recovery")
    bars.legend(frameon=False, fontsize=8, loc="upper center")
    for ax in (scatter, bars):
        frame(ax, percent=ax is bars)
    save(fig, directory, "known-planet-benchmark")


def recovery_figure(directory, summary, rates):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.25), layout="constrained")
    for ax, factor, label, title in zip(axes, ("depth_ppm", "nearest_gap_hours"),
                                      ("Injected peak depth (ppm)", "Nearest observed transit to an internal gap (h)"),
                                      ("A  Recovery by depth", "B  Recovery by gap distance")):
        for i, (method, color, marker, name) in enumerate(zip(summary["methods"], COLORS, MARKERS, LABELS)):
            cells = [r for r in rates if r["method"] == method and r["factor"] == factor]
            x = np.arange(len(cells))
            ranges(ax, x + (i - 1.5) * 0.04, cells, color, marker, name)
        ax.set_xticks(x, [f'{cell["group"]}\nn={cell["n"]}' for cell in cells])
        ax.set(xlabel=label, title=title, ylabel="Injection recovery", ylim=(-0.07, 1.1))
        frame(ax, percent=True)
    axes[0].legend(frameon=False, loc="upper left", fontsize=8)
    save(fig, directory, "injection-recovery-curves")


def heatmap(directory, summary, rates):
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.7), layout="constrained", sharex=True, sharey=True)
    cells = [r for r in rates if r["factor"] == "depth_period"]
    depths = sorted({r["group"] for r in cells})
    periods = sorted({r["period_days"] for r in cells})
    for ax, method, name in zip(axes.flat, summary["methods"], LABELS):
        grid = {(r["group"], r["period_days"]): r for r in cells if r["method"] == method}
        values = np.array([[grid[(d, p)]["estimate"] for p in periods] for d in depths])
        chart = ax.imshow(values, origin="lower", cmap="cividis", norm=Normalize(0, 1), aspect="auto")
        ax.set(xticks=range(len(periods)), xticklabels=periods, yticks=range(len(depths)),
               yticklabels=depths, title=name)
        for i, depth in enumerate(depths):
            for j, period in enumerate(periods):
                cell = grid[(depth, period)]
                ax.text(j, i, f'{cell["k"]}/{cell["n"]}', ha="center", va="center", fontsize=9,
                        color="white" if values[i, j] < 0.49 else "#141921")
    fig.supxlabel("Injected orbital period (days)")
    fig.supylabel("Injected peak depth (ppm)")
    scale = fig.colorbar(chart, ax=axes, shrink=0.72, format=PercentFormatter(1))
    scale.set_label("Recovered fraction")
    save(fig, directory, "period-depth-completeness")


def preprocessing_figure(directory, summary, held):
    fig, (depth, runtime) = plt.subplots(1, 2, figsize=(11, 4.35), layout="constrained")
    depth.axhline(1, ls="--", color="#6d737a", lw=1)
    for i, (group, name, color, shape) in enumerate((
        ("near", "Within 2 h of gap", "#a94e2b", "o"),
        ("far", "At least 2 h from gap", "#00689d", "s"),
    )):
        cells = [summary["depth_preservation"][method][group] for method in summary["methods"]]
        ranges(depth, np.arange(4) + (i - 0.5) * 0.15, cells, color, shape,
               f'{name} ({cells[0]["n"]} trials)')
    depth.set(ylim=(0.33, 1.10), ylabel="Preserved fraction of injected depth",
              title="A  Depth preservation by gap proximity")
    depth.set_xticks(range(4), LABELS)
    depth.legend(frameon=False, fontsize=8, loc="lower right")
    series = [[r["total_seconds"] for r in held if r["method"] == method] for method in summary["methods"]]
    boxes = runtime.boxplot(series, tick_labels=LABELS, patch_artist=True, showfliers=False, widths=0.55,
                            medianprops={"color": "#13212b", "lw": 1.5})
    for patch, color in zip(boxes["boxes"], COLORS):
        patch.set_facecolor(color)
        patch.set_alpha(0.55)
    runtime.set(ylabel="Preprocessing + BLS + scoring (seconds)",
                title=f"B  Runtime per injection ({len(series[0])} per method)")
    for axis in (depth, runtime):
        frame(axis)
    save(fig, directory, "preprocessing-depth-and-runtime")


def control_figure(directory, summary, thresholds):
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 4.05), layout="constrained", sharey=True)
    for ax, group, title in zip(axes, ("injected", "held_out", "catalogue_control"),
                                ("A  Injection recovery (n=144)", "B  Unlabelled controls (n=6)",
                                 "C  Published FP/FA cases (n=6)")):
        for i, (method, color, marker, name) in enumerate(zip(summary["methods"], COLORS, MARKERS, LABELS)):
            rows = [row for row in thresholds if row["method"] == method and row["group"] == group]
            x = np.array([row["threshold"] for row in rows])
            ranges(ax, x + (i - 1.5) * 0.17, rows, color, marker, name)
        ax.set(xticks=x, ylim=(-0.05, 1.09), xlabel="Detection score threshold", title=title)
        frame(ax, percent=True)
    axes[0].set_ylabel("Recovery or threshold-crossing fraction")
    axes[0].legend(frameon=False, fontsize=8, loc="lower left")
    save(fig, directory, "thresholds-and-controls")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("reports/phase3"))
    root = parser.parse_args().results
    summary, rates, thresholds, observations, held = summarize(root)
    matplotlib.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.titlepad": 10,
                               "axes.labelcolor": "#172733", "text.color": "#172733",
                               "svg.hashsalt": "exohunter-phase3"})
    directory = root / "figures"
    benchmark_figure(directory, summary, observations)
    recovery_figure(directory, summary, rates)
    heatmap(directory, summary, rates)
    preprocessing_figure(directory, summary, held)
    control_figure(directory, summary, thresholds)


if __name__ == "__main__":
    main()
