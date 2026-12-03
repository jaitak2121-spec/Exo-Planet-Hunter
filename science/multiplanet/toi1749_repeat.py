"""Test the frozen TOI-1749 clocks on all additional compatible public sectors."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from science.data_access.tess import fetch
from science.multiplanet.toi2096_repeat import discover, measure, read

INVENTORY = Path("experiments/phase6/toi1749-repeat/inventory.json")
CACHE = Path("data/phase6-toi1749-repeat")
FIT = Path("reports/phase6/capped-mask/TOI-1749/fit.json")
OUT = Path("reports/phase6/toi1749-repeat")
FIT_HASH = "8216fdb0660d22ccc81496c7ea94deacb70ba3ba65c9a874ef39241cfd468a45"


def download(product):
    fetch(product, CACHE)


def figure():
    import matplotlib.pyplot as plt

    with (OUT/"scores.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    fig, ax = plt.subplots(figsize=(9, 3.4), layout="constrained")
    for kind, offset, marker, color in (("linear", -.22, "o", "#176080"),
                                         ("modulated", .22, "^", "#bd5a27")):
        valid = [r for r in rows if r["clock"] == kind and r["contrast"]]
        ax.scatter([int(r["sector"])+offset for r in valid], [float(r["contrast"]) for r in valid],
                   marker=marker, color=color, label=kind.capitalize(), s=26)
    ax.axhline(3, color="#454545", linestyle="--", label="Repeat threshold")
    ax.axhline(0, color="#aaaaaa", linewidth=.6)
    ax.set(xlabel="TESS sector", ylabel="Dimming contrast",
           title="TOI-1749 · Frozen clocks in 33 additional sectors")
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(ncols=3, loc="lower center", bbox_to_anchor=(.5,1.09), frameon=False)
    fig.savefig(OUT/"sector-contrasts.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["discover", "download", "replay", "figure"])
    stage = parser.parse_args().stage
    if stage == "discover":
        discover(233602827, (14, 15, 16, 86), INVENTORY)
    elif stage == "download":
        products = [p for p in read(INVENTORY)["products"] if p["sector"]>16 and p["sector"]!=86]
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(download, products))
    elif stage == "figure":
        figure()
    else:
        measure(True, host="TOI-1749", fit_path=FIT, fit_hash=FIT_HASH,
                inventory=INVENTORY, cache=CACHE, output=OUT)
