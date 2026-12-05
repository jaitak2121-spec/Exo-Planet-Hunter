"""Render trigger-cohort precision–recall and differences against the frozen rule."""
import matplotlib.pyplot as plt
import pandas as pd
from sklearn.metrics import precision_recall_curve

from cosmothon_ml.spoc_followup.acquire import HERE
from cosmothon_ml.spoc_followup.evaluate import read


def save(fig, name):
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out / f"{name}.png", dpi=300, bbox_inches="tight")
    path = out / f"{name}.svg"
    fig.savefig(path, bbox_inches="tight", metadata={"Date": None})
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")
    plt.close(fig)


def main():
    plt.rcParams.update({"svg.hashsalt": "spoc-followup", "axes.spines.top": False, "axes.spines.right": False})
    data = read(HERE / "evaluation.json")
    table = pd.read_csv(HERE / "predictions.csv")
    y = table.label == "confirmed"
    colors = {"rules": "#27384f", "logistic": "#27798c", "forest": "#7d589d", "boosted": "#ab572d"}
    labels = {"rules": "Vetting rule", "logistic": "Logistic (primary)", "forest": "Random forest", "boosted": "Boosted trees"}
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for name, color in colors.items():
        precision, recall, _ = precision_recall_curve(y, table[name + "_score"])
        ap = data["reports"][name]["pr_auc_average_precision"]
        ax.step(recall, precision, where="post", label=f"{labels[name]} · AP {ap:.3f}", color=color)
    ax.axhline(y.mean(), color=".6", linewidth=1, linestyle="--", label="Confirmed fraction in sample")
    ax.set(xlim=(0, 1.02), ylim=(0, 1.03), xlabel="Recall", ylabel="Precision",
           title=f"Fresh hosts at SPOC trigger clocks · n = {len(y)}")
    ax.legend(fontsize=8, frameon=False, loc="lower left")
    save(fig, "trigger-precision-recall")

    fig, ax = plt.subplots(figsize=(6, 2.8))
    for i, (name, record) in enumerate(data["paired_differences"].items()):
        a, b = record.get("secondary_bonferroni_95", record["paired_95"])
        x = record["delta_average_precision"]
        ax.hlines(i, a, b, color=colors[name], linewidth=2)
        ax.scatter(x, i, color=colors[name], zorder=3)
    ax.axvline(0, color=".5", linestyle="--", linewidth=1)
    ax.set(yticks=range(3), yticklabels=[labels[n] for n in data["paired_differences"]],
           xlabel="Average precision difference (model minus vetting rule)", ylim=(2.6, -.6),
           title="Paired host bootstrap across the three catalogue strata")
    fig.text(.5, -.01, "95% primary interval and multiplicity-adjusted secondary intervals", ha="center", fontsize=8)
    save(fig, "paired-model-rule-differences")


if __name__ == "__main__":
    main()
