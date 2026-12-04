"""Sector-balanced stacking with common and independent sector phase shifts."""
import argparse
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet.cross_system import MANIFEST, curve, read, score
from science.multiplanet import toi1749_repeat as repeat
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi1749-stack")
CLOCKS = ("linear", "modulated")
GRID = 64


def inputs(source=repeat, host_name="TOI-1749", sector_count=34):
    prior = read(source.OUT / "measurements.json")
    if digest(source.FIT) != source.FIT_HASH or digest(source.INVENTORY) != prior["inventory_sha256"]:
        raise ValueError("Fit or inventory changed")
    specs = [dict(s, cache=str(source.CACHE)) for s in prior["sectors"]]
    host = next(h for h in read(MANIFEST) if h["host"] == host_name)
    control = next(r for r in read(source.FIT.with_name("test.json"))["rows"] if r["arm"] == "tracked")
    specs.append(dict(host["test"][0], depths_ppm={k: control["models"][k]["depths_ppm"] for k in CLOCKS}))
    last_training = max(s["sector"] for s in host["training"])
    expected = [p["sector"] for p in read(source.INVENTORY)["products"] if p["sector"] > last_training]
    if [s["sector"] for s in specs] != expected or len(specs) != sector_count:
        raise ValueError("Unexpected sector roster")
    return specs


def sector_grid(spec, fit, *, prepared=None):
    lc = curve(spec) if prepared is None else prepared
    rows = []
    for name in CLOCKS:
        model = fit["winners"][name]
        epoch, period, sine, cosine = model["coefficients"]
        for index in range(GRID):
            shifted = dict(model, coefficients=[epoch + period * index / GRID, period, sine, cosine])
            depths = score(lc, [], shifted, fit["width"])["depths_ppm"]
            if index == 0 and depths != spec["depths_ppm"][name]:
                raise ValueError("On-clock depths differ from the frozen results")
            if len(depths) < 3:
                raise ValueError("Insufficient phase coverage")
            rows.append(dict(clock=name, sector=spec["sector"], phase_index=index,
                             windows=len(depths), median_ppm=np.median(depths)))
    return rows


def analyze(rows, sectors, *, paired_draws=None):
    matrices = {}
    for name in CLOCKS:
        values = {(r["sector"], r["phase_index"]): r["median_ppm"] for r in rows if r["clock"] == name}
        matrices[name] = np.array([[values[s, i] for i in range(GRID)] for s in sectors])
    n = len(sectors)
    phases = np.random.default_rng(2096).integers(GRID, size=(9999, n))
    draws = np.random.default_rng(1749).integers(n, size=(10000, n))
    simulated = {k: v[np.arange(n), phases].mean(axis=1) for k, v in matrices.items()}
    if paired_draws is not None:
        paired_draws.update(simulated)
    max_null = np.maximum(simulated["linear"], simulated["modulated"])
    summary = {}
    for name, matrix in matrices.items():
        curve_ppm = matrix.mean(axis=0)
        observed = curve_ppm[0]
        bootstrap = matrix[:, 0][draws].mean(axis=1)
        excluded = (matrix[:, 0].sum() - matrix[:, 0]) / (n - 1)
        summary[name] = dict(stack_ppm=observed, event_windows=sum(r["windows"] for r in rows
                             if r["clock"]==name and r["phase_index"]==0),
                             bootstrap95_ppm=np.percentile(bootstrap, [2.5, 97.5]).tolist(),
                             leave_one_out_ppm=dict(zip(map(str, sectors), excluded)),
                             common_phase_stack_ppm=curve_ppm.tolist(),
                             common_rank=int(sum(curve_ppm >= observed)),
                             random_phase_p=(1+int(sum(simulated[name]>=observed)))/10000,
                             paired_max_p=(1+int(sum(max_null>=observed)))/10000)
    return summary


def plot(summary, output=OUT, title="TOI-1749 · 34 post-training TESS sectors"):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 3.7), layout="constrained")
    for name in CLOCKS:
        values = summary[name]["common_phase_stack_ppm"]
        line, = ax.plot(np.arange(GRID)/GRID, values, label=name.capitalize())
        ax.scatter([0], [values[0]], color=line.get_color(), zorder=4)
    ax.axhline(0, color="gray", linewidth=.7)
    ax.set(xlabel="Common shift (fraction of linear period; zero = frozen clock)",
           ylabel="Sector-balanced depth (ppm)", title=title)
    ax.legend()
    fig.savefig(output / "phase-controls.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    fit = read(repeat.FIT)["tracked"]
    specs = inputs()
    if args.smoke:
        print(len(sector_grid(specs[0], fit)), "sector/clock/phase rows verified")
    else:
        rows = [r for spec in specs for r in sector_grid(spec, fit)]
        sectors = [spec["sector"] for spec in specs]
        summary = analyze(rows, sectors)
        write_table(OUT/"sector-phases.csv", rows)
        write_json(OUT/"summary.json", dict(sectors=sectors, fit_sha256=repeat.FIT_HASH, clocks=summary))
        plot(summary)
