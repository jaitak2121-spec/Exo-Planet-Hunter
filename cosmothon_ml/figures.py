"""Render the evidence figures from frozen experimental records."""
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_curve

from cosmothon_ml.acquire import write
from cosmothon_ml.train import OUT, load, score, truth

FIGURES = OUT / "figures"
COLORS = ("#27798c", "#7e589d", "#aa572c", "#57715b", "#46659e", "#88642c")
NAMES = ("majority", "snr", "rules", "logistic", "forest", "boosted")
LABELS = ("Majority", "S/N", "Vetting rules", "Logistic", "Random forest", "Boosted trees")


def save(fig, name):
    fig.savefig(FIGURES / f"{name}.png", dpi=300, bbox_inches="tight")
    svg = FIGURES / f"{name}.svg"
    fig.savefig(svg, dpi=300, bbox_inches="tight", metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


def main():
    FIGURES.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "svg.hashsalt": "exohunter-ml"})
    results = json.loads((OUT / "evaluation.json").read_text())
    frozen = json.loads((OUT / "frozen.json").read_text())
    models = results["results"]
    selected = results["selected"]
    test = pd.read_csv(OUT / "predictions.csv")
    y = truth(test)

    fig, ax = plt.subplots(figsize=(7, 3))
    counts = pd.DataFrame(results["split_counts"]).T.loc[["train", "validation", "test"]]
    counts = counts[["confirmed", "FP", "FA"]]
    counts.plot.barh(stacked=True, ax=ax, color=COLORS[:3], rot=0)
    ax.invert_yaxis()
    ax.set(xlabel="Distinct stellar hosts", title="Catalogue labels by frozen host split")
    ax.legend(labels=("Confirmed planet", "False positive", "False alarm"), frameon=False)
    for container in ax.containers:
        ax.bar_label(container, label_type="center", color="white")
    save(fig, "host-splits")

    fig, ax = plt.subplots(figsize=(8, 4))
    x = np.arange(len(NAMES))
    for shift, key, label, color in ((-.18, "pr_auc_average_precision", "Average precision", COLORS[0]),
                                     (.18, "f1", "F1 at frozen cutoff", COLORS[1])):
        values = np.array([models[n][key] for n in NAMES])
        bounds = np.array([models[n][key + "_95"] for n in NAMES]).T
        ax.bar(x + shift, values, .34, color=color, label=label)
        ax.vlines(x + shift, *bounds, color="#1a2632", linewidth=1, label=None)
    ax.set(xticks=x, xticklabels=(*LABELS[:4], "Forest", "Boosted"), ylim=(0, 1.1),
           ylabel="Held-out score")
    ax.set_title(f"Model comparison on {len(test)} unseen hosts", pad=30)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.0), ncols=2)
    fig.text(.5, -.015, "Vertical bars show 95% host-bootstrap intervals", ha="center", fontsize=9)
    save(fig, "model-comparison")

    fig, ax = plt.subplots(figsize=(4.6, 3.7))
    matrix = np.array(models[selected]["confusion"])
    ax.imshow(matrix, cmap="Blues")
    for row, col in np.ndindex(matrix.shape):
        ax.text(col, row, matrix[row, col], ha="center", va="center",
                color="white" if matrix[row, col] > matrix.max() / 2 else "#142c42", fontsize=16)
    ax.set(xticks=[0, 1], yticks=[0, 1], xticklabels=["Non-planet", "Planet"],
           yticklabels=["Non-planet", "Confirmed"], xlabel="Hard classification",
           ylabel="Catalogue reference", title=f"Frozen logistic cutoff · {len(test)} held-out hosts")
    save(fig, "confusion-matrix")

    for name, title, curve, labels in (
        ("precision-recall", "Precision–recall", precision_recall_curve, ("Recall", "Precision")),
        ("roc", "Receiver operating characteristic", roc_curve, ("False positive rate", "True positive rate")),
    ):
        fig, ax = plt.subplots(figsize=(6, 4))
        for model, label, color in zip(NAMES, LABELS, COLORS, strict=True):
            a, b, _ = curve(y, test[model + "_score"])
            ax.plot(b if name == "precision-recall" else a, a if name == "precision-recall" else b,
                    label=label, color=color, linewidth=1.5, alpha=.9)
        ax.set(xlabel=labels[0], ylabel=labels[1], title=f"{title} · {len(test)} held-out hosts")
        ax.legend(frameon=False, fontsize=8)
        save(fig, name)

    fig, ax = plt.subplots(figsize=(5, 4))
    ax.plot([0, 1], [0, 1], color=".6", linestyle="--")
    for model, label, color in zip(NAMES[3:], LABELS[3:], COLORS[3:], strict=True):
        points = models[model]["calibration"]
        ax.plot(points["mean"], points["fraction"], "o-", color=color, label=label)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Mean model score", ylabel="Observed confirmed fraction",
           title=f"Reliability on an enriched set · {len(test)} hosts")
    ax.legend(frameon=False)
    save(fig, "calibration")

    valid = load().query("split == 'validation'")
    entry = frozen["models"][selected]
    y_valid = truth(valid)
    baseline = average_precision_score(y_valid, score(selected, valid, entry))
    rng = np.random.default_rng(2026)
    drops = {}
    for column in entry["features"]:
        permuted = valid.copy()
        values = [
            baseline - average_precision_score(
                y_valid, score(selected, permuted.assign(**{column: rng.permutation(valid[column])}), entry)
            )
            for _ in range(30)
        ]
        drops[column] = {"mean": float(np.mean(values)), "sd": float(np.std(values, ddof=1))}
    write(OUT / "importance.json", dict(validation_hosts=len(valid), repeats=30, baseline_ap=baseline, drops=drops))
    fig, ax = plt.subplots(figsize=(7, 5))
    ordered = sorted(drops, key=lambda key: drops[key]["mean"])
    ax.barh(ordered, [drops[k]["mean"] for k in ordered], xerr=[drops[k]["sd"] for k in ordered],
            color=COLORS[0], alpha=.85)
    ax.axvline(0, color=".35", linewidth=.8)
    ax.set(xlabel="Drop in validation average precision (mean ± permutation SD)",
           title=f"Logistic feature permutation · {len(valid)} validation hosts")
    save(fig, "feature-importance")

    cases = json.loads((OUT / "demo-cases.json").read_text())[:2]
    fig, axes = plt.subplots(1, len(cases), figsize=(9, 3.4), squeeze=False)
    for ax, case in zip(axes[0], cases, strict=True):
        fold = np.array(case["fold"])
        ax.scatter(fold[:, 0], fold[:, 1], color=COLORS[0], s=12, alpha=.75)
        ax.axvline(0, color=".5", linestyle="--", linewidth=.8)
        ax.set(title=f"TOI-{case['toi']} · {case['reference']}\n{case['decision']} (score {case['score']:.2f})",
               xlabel="Hours from supplied mid-transit", ylabel="Relative flux (ppm)")
    fig.tight_layout()
    save(fig, "heldout-cases")

    fig, ax = plt.subplots(figsize=(11, 3.6))
    ax.axis("off")
    blocks = [
        (.12, .68, "Public SPOC FITS\n+ TOI period, epoch, duration"),
        (.37, .68, "Per-light-curve\nquality filtering and folding"),
        (.63, .68, "11 photometric\nvetting features"),
        (.88, .68, "Frozen classifier\nand rule comparison"),
        (.12, .24, "NASA label snapshot\ntraining and audit only"),
        (.37, .24, "Host-disjoint split\ntrain / validation / test"),
        (.63, .24, "Fit training transforms\nselect on validation"),
        (.88, .24, "Score, abstention\nand reported limitations"),
    ]
    for x, ypos, label in blocks:
        ax.text(x, ypos, label, ha="center", va="center", transform=ax.transAxes, fontsize=10,
                bbox=dict(boxstyle="round,pad=.55", facecolor="#eaf4f9", edgecolor=COLORS[0]))
    for x in (.24, .50, .76):
        for ypos in (.24, .68):
            ax.annotate("", (x + .025, ypos), (x - .025, ypos), xycoords="axes fraction", arrowprops=dict(arrowstyle="->"))
    for x, start, end in ((.88, .56, .36), (.63, .37, .54)):
        ax.annotate("", (x, end), (x, start), xycoords="axes fraction", arrowprops=dict(arrowstyle="->"))
    save(fig, "ml-architecture")


if __name__ == "__main__":
    main()
